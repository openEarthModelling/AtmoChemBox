import re
from io import StringIO
import ruamel.yaml
from ruamel.yaml.comments import CommentedSeq, CommentedMap

from .parsers.rate_registry.base import ExactFloat

# 1. Custom float subclass to enforce scientific notation in YAML
class ScientificFloat(float):
    """
    Wrapper class to force scientific notation (e.g., 1.2345e-12) during YAML dumping.
    Standard Python floats might be formatted as 0.000... or default string representation,
    which can lose precision or readability for very small reaction rates.
    """
    pass

# 2. Representer function: tells ruamel.yaml how to format ScientificFloat
def sci_float_representer(dumper, data):
    # Format as scientific notation: lowercase 'e', 4 decimal places
    formatted_val = "{:.4e}".format(data)
    # Explicitly tag as float so YAML parsers read it as a number, not a string
    return dumper.represent_scalar('tag:yaml.org,2002:float', formatted_val)


def _exact_float_str(data) -> str:
    """Shortest round-trip representation of a float, kept YAML-float-safe.

    ``repr`` gives the shortest string that parses back to the same double,
    but bare exponent forms like ``1e+15`` do not resolve as floats under
    strict YAML 1.1 resolvers (no decimal point) — re-insert ``.0`` there.
    """
    s = repr(float(data))
    if 'e' in s or 'E' in s:
        mant, sep, exp = s.partition('e')
        if '.' not in mant:
            mant += '.0'
        s = f"{mant}e{exp}"
    elif '.' not in s and s.lstrip('+-').isdigit():
        s += '.0'
    return s


# Representer for ExactFloat: full-precision emission for the consolidated
# gc-* custom-rate params (see parsers/rate_registry/base.py). Native
# Arrhenius rows, the het registry, and the WRF path stay on ScientificFloat.
def exact_float_representer(dumper, data):
    return dumper.represent_scalar('tag:yaml.org,2002:float', _exact_float_str(data))


def parse_side(side_str):
    """Parse one equation side into {name: signed coefficient}.

    Understands the transformer's term grammar — terms separated by ` + ` or
    ` - `, each `[coefficient] name` — including the KPP net-consumption
    dialect (`A + B => C - 0.11 PAR`: PAR is net-consumed). Mirrors the
    whitespace-bounded sign handling of ChemMechSim's _parse_terms.
    """
    s = re.sub(r'\s-\s', ' + -', side_str.strip())
    counts = {}
    for p in s.split('+'):
        p = p.strip()
        if not p:
            continue
        m = re.match(r'^(-?)\s*(\d+\.?\d*(?:[eE][+-]?\d+)?)?\s*(.+)$', p)
        if not m or not m.group(3):
            continue
        sign = -1.0 if m.group(1) == '-' else 1.0
        coeff = float(m.group(2)) if m.group(2) else 1.0
        nm = m.group(3).strip()
        counts[nm] = counts.get(nm, 0.0) + sign * coeff
    return counts


def format_side(counts):
    """Inverse of parse_side: rebuild a ` + `/` - `-separated side string."""
    out = ''
    for nm, c in counts.items():
        mag = abs(c)
        if mag == 1.0:
            text = nm
        elif float(mag).is_integer():
            text = f"{int(mag)} {nm}"
        else:
            text = f"{mag:g} {nm}"
        if not out:
            out = f"- {text}" if c < 0 else text
        else:
            out += f" - {text}" if c < 0 else f" + {text}"
    return out

class CanteraYamlWriter:
    """
    Generates a Cantera-compliant YAML file from the intermediate dictionary representation.
    
    Key Features:
    - Custom formatting for floating-point numbers (ScientificFloat).
    - Handling of Cantera specific quirks (e.g., catalyst simplification bug).
    - Structuring for readability (Flow style vs Block style).
    """

    def __init__(self, mechanism_name="gas", emit_species_thermo=True,
                 convert_catalysts=True):
        self.mechanism_name = mechanism_name
        # Batch8: per-species constant-cp thermo blocks are dead weight for
        # kinetics-only consumers; `--no-species-thermo` omits them. The phase
        # `thermo: ideal-gas` line and per-species `composition` stay in both
        # modes — loaders (ChemMechSim) require both.
        self.emit_species_thermo = emit_species_thermo
        # Engine dialect (`--engine`): cantera=True converts true catalysts to
        # three-body M rows (Cantera 3.0 both-sides loading quirk); chemmechsim
        # (False) keeps every equation verbatim — ChemMechSim's parser/rate law
        # handle species on both sides natively. The symmetry guard inside the
        # conversion (recycle rows never convert) applies in both modes.
        self.convert_catalysts = convert_catalysts
        self.yaml = ruamel.yaml.YAML()
        # Set indentation: mapping (keys) 2 spaces, sequences (lists) 4 spaces
        self.yaml.indent(mapping=2, sequence=4, offset=2)
        self.yaml.width = 4096 # Prevent line wrapping for long equations
        self.yaml.preserve_quotes = True
        
        # 3. Register the custom float representers
        self.yaml.register_class(ScientificFloat)
        self.yaml.representer.add_representer(ScientificFloat, sci_float_representer)
        self.yaml.representer.add_representer(ExactFloat, exact_float_representer)

    def to_yaml(self, cantera_dict: dict, units: dict = None) -> str:
        """
        Converts the dictionary into a complete Cantera YAML string.
        """
        final_dict = self._build_final_dict(cantera_dict, units)

        # --- Apply "Flow Style" to specific sections for compactness ---
        # Flow style uses { key: val } and [ item, item ] instead of multiline blocks.
        if 'units' in final_dict:
            final_dict['units'] = self._to_flow_style(final_dict['units'])
        
        # Phase definitions usually look better with inline lists for elements/species
        if 'phases' in final_dict:
            for phase in final_dict['phases']:
                if 'elements' in phase:
                    phase['elements'] = self._to_flow_style(phase['elements'])
                if 'species' in phase:
                    phase['species'] = self._to_flow_style(phase['species'])
        
        # Species definitions: composition and thermo data are compact
        if 'species' in final_dict:
            for species in final_dict['species']:
                if 'composition' in species:
                    species['composition'] = self._to_flow_style(species['composition'])
                if 'thermo' in species:
                    species['thermo'] = self._to_flow_style(species['thermo'])
        
        string_stream = StringIO()
        self.yaml.dump(final_dict, string_stream)
        yaml_str = string_stream.getvalue()
        
        # --- Post-Processing Fix ---
        # Replace the auto-generated anchor ID for RO2 efficiencies (if any) with a readable name.
        # This makes the YAML easier to debug manually.
        import re
        match = re.search(r'&(id\d+)', yaml_str)
        if match:
            anchor_id = match.group(1)
            yaml_str = yaml_str.replace(f'&{anchor_id}', '&RO2_efficiencies')
            yaml_str = yaml_str.replace(f'*{anchor_id}', '*RO2_efficiencies')
            
        return yaml_str

    def _build_final_dict(self, cantera_dict: dict, units: dict = None) -> dict:
        """Assembles the final YAML structure, including headers, phase info, and reaction list."""
        
        species_names = [s['name'] for s in cantera_dict['species']]

        # Auto-detect elements based on species composition
        elements = set()
        for s in cantera_dict['species']:
            if s.get('composition'):
                elements.update(s['composition'].keys())
        
        # Add Argon if both O and N are present (common for air mechanism)
        if 'O' in elements and 'N' in elements:
            elements.add('Ar')

        phase_dict = {
            'name': self.mechanism_name,
            'thermo': 'ideal-gas',
            'kinetics': 'gas',
            'species': sorted(species_names),
            # Important: Allow M to coexist with explicit species in 3-body reactions
            'explicit-third-body-duplicates': 'mark-duplicate', 
        }
        
        if elements:
            phase_dict['elements'] = sorted(list(elements))
        
        if units is None:
            units = {
                'length': 'cm', 'time': 's', 'quantity': 'molec', 'activation-energy': 'K'
            }
            
        description = ruamel.yaml.scalarstring.LiteralScalarString(
            'Mechanism converted from KPP.\n'
            f'Units: {units}\n'
            "Note: 'hv' is removed from reactants as it is not a mass species.\n"
            "Note: 'SUN' factor is assumed to be 1.0 for the base rates. \n"
            'Photolysis rates should be adjusted in the simulation code.'
        )

        # Initialize simple thermo data (Constant Cp) for all species
        # In a real scenario, this should come from a thermo database.
        if self.emit_species_thermo:
            for s in cantera_dict['species']:
                s['thermo'] = {
                    'model': 'constant-cp', 'T0': 298.15, 'h0': 0, 's0': 0, 'cp0': 0
                }

        final_reactions = CommentedSeq()
        
        # --- Reaction Processing & Catalytic Fix ---
        # Why this exists (cantera engine dialect only): species-on-both-sides
        # rows that are element-UNBALANCED (mozart_mosaic VBS SOA production
        # `OH + TOLUENE => OH + TOLUENE + CVASOA4` creates CVASOA4 ex nihilo)
        # fail Cantera's Reaction::checkBalance on load, and rows whose
        # `orders` name the both-sides species fail Reaction::validate.
        # Rewriting the catalyst to a three-body collider `A + M => B + C + M`
        # with `efficiencies {OH: 1.0}, default-efficiency: 0.0` makes the row
        # loadable and keeps the rate's catalyst dependence. (Empirically
        # verified on cantera 3.2.0: for element-BALANCED rows the verbatim
        # form also loads and gives bit-identical rates — Cantera >= 3.0 does
        # NOT cancel both-sides species; they stay ordinary reactants.)
        # ChemMechSim never needs this (rate over reactant coefficients, ODE
        # via net products-minus-reactants), hence convert_catalysts=False.

        for r in cantera_dict['reactions']:
            rxn = CommentedMap()
            
            is_catalytic_fix = False
            catalyst_species = None
            original_equation = r['equation']
            rate_info = r['rate-constant']
            r_type_check = rate_info.get('type', 'arrhenius')
            
            # Detect catalytic pattern only for simple Arrhenius reactions,
            # and only in the cantera engine dialect
            if self.convert_catalysts and r_type_check == 'arrhenius':
                lhs, rhs = original_equation.split('=>')

                reacs = parse_side(lhs)
                prods = parse_side(rhs)

                # A catalyst must appear with a POSITIVE coefficient on both
                # sides. KPP net-consumption rows put species on the product
                # side with negative coefficients (`A => B - 0.11 PAR`); those
                # are net consumption and must never trigger this conversion.
                # It must also appear with the SAME coefficient on both sides:
                # the conversion below deletes the species wholesale, which
                # preserves net stoichiometry only for a true catalyst.
                # Recycle rows (`ICNOO + NO = 0.67 ICNOO + ... NO2 + ...`,
                # `MP + OH = 0.3 OH + 0.7 MO2 + ...`) regenerate the species
                # fractionally — deleting it would create/destroy atoms
                # (0.33 N per ICNOO event) and radical budget. Those keep the
                # species on both sides of the emitted equation, which both
                # Cantera and ChemMechSim parse natively.
                common = {nm for nm, c in reacs.items() if c > 0} & \
                    {nm for nm, c in prods.items() if c > 0}
                common = {nm for nm in common
                          if abs(reacs[nm] - prods[nm]) < 1e-12}
                
                if common:
                    # Two-catalyst VBS rows (mozart_mosaic `{S021} OH + TOLUENE
                    # = OH + TOLUENE + CVASOA4`) reach here with both species
                    # valid: pick deterministically — the first catalyst in the
                    # equation's own reactant order. `common` is a set, so
                    # `list(common)[0]` was hash-seed-random across processes
                    # and two runs of the same mechanism emitted different YAML.
                    cand = next((nm for nm in reacs if nm in common), None)
                    # Check if the catalyst is explicitly required in the rate order
                    if cand is not None and 'orders' in r and cand in r['orders']:
                        catalyst_species = cand
                        is_catalytic_fix = True

            if is_catalytic_fix and catalyst_species:
                # Work on a copy (both levels): to_yaml may be called on the
                # same cantera_dict twice (the --engine dialects invite it),
                # and the mutations below must not leak back — a second,
                # convert_catalysts=False pass would otherwise emit the
                # verbatim equation still typed three-body with stale
                # efficiencies. (The rate_const.pop('order') below is the
                # same hazard.)
                r = dict(r)
                r['rate-constant'] = dict(r['rate-constant'])

                # 1. Rewrite Equation: Remove catalyst, add M
                def remove_species_from_side(side_str, sp):
                    p_dict = parse_side(side_str)
                    if sp in p_dict:
                        del p_dict[sp]
                    return format_side(p_dict)

                new_lhs = remove_species_from_side(lhs, catalyst_species)
                new_rhs = remove_species_from_side(rhs, catalyst_species)

                if new_lhs: new_lhs += " + M"
                else: new_lhs = "M"

                if new_rhs: new_rhs += " + M"
                else: new_rhs = "M"

                rxn['equation'] = f"{new_lhs} => {new_rhs}"

                # 2. Change Type to Three-Body
                r['rate-constant']['type'] = 'three-body'

                # 3. Set Efficiencies: Catalyst=1.0, Others=0.0
                effs = {catalyst_species: 1.0}
                r['rate-constant']['efficiencies'] = effs
                r['rate-constant']['default-efficiency'] = 0.0
                
                # 4. Remove 'orders' since Three-Body handles M automatically
                if 'orders' in r:
                    del r['orders']
                
                note = r.get('note', '')
                r['note'] = note + f" [Converted to Three-Body to preserve catalyst {catalyst_species}]"

            else:
                rxn['equation'] = r['equation']
            
            # --- Copy Properties ---
            if r.get('id'): rxn['id'] = r['id']
            if r.get('duplicate'): rxn['duplicate'] = True
            if 'note' in r: rxn['note'] = r['note']
            if r.get('negative-A'): rxn['negative-A'] = True
            
            rate_const = r['rate-constant']
            
            if 'order' in rate_const:
                rxn['order'] = rate_const.pop('order')

            r_type = rate_const.get('type')
            
            # --- Flatten / Format Rate Parameters ---
            # Falloff / Troe types need flattening of low/high P constants
            if r_type in ['falloff', 'troe', 'chemically-activated', 'simplified-troe']:
                # Cantera uses 'falloff' for all sub-types (Lindemann, Troe, etc.)
                rxn['type'] = 'falloff'
                for k, v in rate_const.items():
                    if k in ['low-P-rate-constant', 'high-P-rate-constant'] and isinstance(v, dict):
                        if 'A' in v:
                            v['A'] = ScientificFloat(float(v['A']))
                        rxn[k] = self._to_flow_style(v)
                    elif k == 'Troe':
                         rxn[k] = self._to_flow_style(v)
                    elif k != 'type':
                        rxn[k] = v
                        
            # Custom / Extensible Rates: Flatten all parameters
            elif r_type in ['zenith-angle-photolysis', 'sun-power-photolysis', 'sigmoid-branching', 'tunneling-arrhenius']:
                 for k, v in rate_const.items():
                     if k in ['A', 'B', 'C', 'D', 'l', 'm', 'n', 'C']:
                         try:
                             rxn[k] = ScientificFloat(float(v))
                         except:
                             rxn[k] = v
                     else:
                         rxn[k] = v
                         
            # Three-Body: Efficiencies need to be outside rate-constant usually, 
            # but Cantera format allows them inline or separate. We put them at top level of reaction?
            # Actually Cantera YAML expects type: three-body inside 'rate-constant', 
            # and 'efficiencies' inside 'rate-constant' or top level?
            # Standard Cantera YAML:
            # rate-constant: { type: three-body, A: ..., b: ..., Ea: ..., efficiencies: ... }
            elif r_type == 'three-body':
                 rate_out = CommentedMap()
                 for k, v in rate_const.items():
                     if k in ['efficiencies', 'default-efficiency']:
                         rxn[k] = self._to_flow_style(v) if isinstance(v, dict) else v
                     elif k == 'type':
                         rxn['type'] = v
                     else:
                         if k == 'A':
                             rate_out[k] = ScientificFloat(float(v))
                         else:
                             rate_out[k] = v
                 rxn['rate-constant'] = rate_out

            elif r_type == 'photo':
                # GEOS-Chem photolysis: PHOTOL(N) — placeholder for external rate data
                photo_idx = rate_const.get('photolysis-index')
                rate_out = CommentedMap()
                rate_out['type'] = 'arrhenius'
                rate_out['A'] = ScientificFloat(0.0)
                rate_out['b'] = 0.0
                rate_out['Ea'] = 0.0
                rate_out.fa.set_flow_style()
                rxn['rate-constant'] = rate_out
                if photo_idx is not None:
                    rxn['photolysis-index'] = photo_idx

            elif r_type == 'custom-rate':
                # Cantera extensible-rate: type=<name>, params as top-level keys
                func_name = rate_const.get('rate_class', '?')

                if 'function_name' in rate_const:
                    # Heterogeneous reaction: output type + het-params section
                    rxn['type'] = func_name
                    het_params = CommentedMap()
                    het_params['function'] = rate_const['function_name']
                    for k, v in rate_const.items():
                        if k in ('type', 'rate_class', 'cantera_type', 'function_name', 'order'):
                            continue
                        het_params[k] = v
                    # Scalar-only params (halide/K_MT/K_CLD rows) stay flow
                    # style; rich table-driven uptake rows (nested terms) go
                    # block style for readability.
                    if not any(isinstance(v, (list, dict))
                               for v in het_params.values()):
                        het_params.fa.set_flow_style()
                    rxn['het-params'] = het_params
                else:
                    # Standard gas-phase custom-rate: flatten params as top-level keys
                    rxn['type'] = func_name
                    for k, v in rate_const.items():
                        if k in ('type', 'rate_class', 'cantera_type'):
                            continue
                        if k == 'order':
                            rxn[k] = v
                        elif isinstance(v, ExactFloat):
                            # Full-precision param (gc-* builders): repr round-trip
                            rxn[k] = v
                        else:
                            try:
                                rxn[k] = ScientificFloat(float(v))
                            except (ValueError, TypeError):
                                rxn[k] = v

            elif r_type == 'custom-geoschem':
                # GEOS-Chem custom rate function — placeholder for extensible-rate implementation
                func_name = rate_const.get('function_name', '?')
                func_args = rate_const.get('args', [])
                rate_out = CommentedMap()
                rate_out['type'] = 'arrhenius'
                rate_out['A'] = ScientificFloat(0.0)
                rate_out['b'] = 0.0
                rate_out['Ea'] = 0.0
                rate_out.fa.set_flow_style()
                rxn['rate-constant'] = rate_out
                # Preserve function metadata for future custom-rate implementation
                rxn['geoschem-function'] = func_name
                rxn['geoschem-args'] = [str(a) for a in func_args]

            else:
                # Standard Arrhenius
                if 'A' in rate_const:
                    val = float(rate_const['A'])
                    rate_const['A'] = ScientificFloat(val)
                rxn['rate-constant'] = rate_const # Use block style
            
            final_reactions.append(rxn)
            
            # Add metadata comments to the YAML output
            if 'label' in r and 'kpp_equation' in r:
                comment = f"{r['label']}: {r['kpp_equation']}"
                if 'rate_str' in r:
                    comment += f"\nOriginal Rate Expression: {r['rate_str']}"
                if 'expanded_rate_str' in r:
                    comment += f"\nExpanded Rate Expression: {r['expanded_rate_str']}"
                kpp_comment = r.pop('kpp-comment', None)
                if kpp_comment:
                    comment += f"\nReference: {kpp_comment}"
                rxn.yaml_set_start_comment(comment)
            else:
                # No label but might have kpp-comment
                kpp_comment = r.pop('kpp-comment', None)
                if kpp_comment:
                    rxn.yaml_set_start_comment(f"Reference: {kpp_comment}")

        # Mark duplicate equations across reactions (Cantera requires explicit declaration)
        from collections import Counter
        eq_counts = Counter(r.get('equation', '') for r in final_reactions)
        for r in final_reactions:
            if eq_counts.get(r.get('equation', ''), 0) > 1:
                r['duplicate'] = True

        # Append HetState schema to description if heterogeneous reactions are present
        has_het = any('het-params' in r for r in final_reactions)
        if has_het:
            het_schema = (
                "\n"
                "HetState external fields required for heterogeneous reactions:\n"
                "  NUMDEN: float [molec/cm3] — Air number density\n"
                "  SUNCOS: float [cos(zenith)] — Solar zenith angle cosine\n"
                "  Area_SSA: float [cm2/cm3] — SSA aerosol surface area\n"
                "  AerRad: float [cm] — Aerosol radius\n"
                "  xH2O: float — Aerosol water mass fraction\n"
                "  pHSSA: float — SSA pH\n"
                "  f_Alk_Dust: float — Alkaline dust fraction\n"
                "  f_Alk_SALA: float — Alkaline sea-salt fraction\n"
                "  HCl_theta: float — HCl equilibrium uptake coefficient\n"
                "  HBr_theta: float — HBr equilibrium uptake coefficient\n"
                "  HNO3_theta: float — HNO3 equilibrium uptake coefficient\n"
                "  KHETI_SLA: float — Sulfate/sea-salt uptake scaling\n"
                "  f_Acid_SALA: float — Acidified sea-salt fraction\n"
                "  f_Acid_SS: float — Acidified sulfate fraction\n"
                "  SSA_is_Nitrate: bool — Whether SSA contains nitrate\n"
                "  SSA_is_Chloride: bool — Whether SSA contains chloride\n"
                "  frac_Br_Cld: float — Fraction of Br in cloud\n"
            )
            description = ruamel.yaml.scalarstring.LiteralScalarString(
                str(description) + het_schema
            )

        # Add KPP species description comments as inline end-of-line comments
        final_species = CommentedSeq()
        for s in cantera_dict['species']:
            kpp_comment = s.pop('kpp-comment', None)
            if kpp_comment:
                cm = CommentedMap(s.items())
                cm.yaml_add_eol_comment(kpp_comment, key='name')
                final_species.append(cm)
            else:
                final_species.append(s)

        return {
            'description': description,
            'units': units,
            'phases': [phase_dict],
            'species': final_species,
            'reactions': final_reactions,

        }
    def _to_flow_style(self, data):
        """Helper to force flow style (inline JSON-like) for lists/dicts."""
        if isinstance(data, dict):
            fs_data = ruamel.yaml.comments.CommentedMap(data.items())
            fs_data.fa.set_flow_style()
            return fs_data
        elif isinstance(data, list):
            fs_data = ruamel.yaml.comments.CommentedSeq(data)
            fs_data.fa.set_flow_style()
            return fs_data
        return data