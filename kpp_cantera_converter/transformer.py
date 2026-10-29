"""
Transforms a KPP parse tree directly into a Python dictionary.
This version relies on modular parsers.
"""
import sys
from lark import Tree, Token
import os
import hashlib
import re
import logging

from .parsers.fortran_reader import FortranReader
from .parsers.kpp_extractor import KPPInlineExtractor
from .parsers.rate_solver import RateEquationSolver

logger = logging.getLogger(__name__)

# KPP rows like `AROMPN = AROMCO3 + NO2 : GC_PAN_abab(...)*0.67d0` put the
# scalar multiplier AFTER the function call.  The function-call parser only
# absorbs the leading `coef * NAME(...)` form into FunctionCall.coef, so a
# trailing factor silently vanished (the row emitted unscaled).  Hoist it to
# the front where the existing coef plumbing (FunctionCall.coef ->
# lookup_function(coef=...) -> registry `scale`) picks it up.
_TRAILING_RATE_COEF_RE = re.compile(
    r"^(?P<call>[A-Za-z_]\w*\s*\(.*\))\s*\*\s*(?P<coef>[0-9][0-9.eEdD+-]*)\s*$")


def _hoist_trailing_rate_coef(rate_str: str) -> str:
    """Rewrite ``NAME(args)*coef`` into ``coef * NAME(args)`` (no-op otherwise)."""
    m = _TRAILING_RATE_COEF_RE.match(rate_str.strip().rstrip(';').strip())
    if not m:
        return rate_str
    return f"{m.group('coef')} * {m.group('call').strip()}"


# GEOS-Chem writes air-number-density-dependent termolecular rates as
# `GCARR_ab(6.00d-34, 2.4d0)*NUMDEN` (O + O2 = O3): k = A*(300/T)^b * NUMDEN.
# The function-call parser drops the trailing NUMDEN symbol, which used to
# emit a plain M-less Arrhenius ~2e19x too small.  NUMDEN is air density, i.e.
# the all-species-sum third body (the YAML carries N2/O2/H2O carriers), so the
# exact encoding is a native three-body with the same A/b.
_TRAILING_NUMDEN_RE = re.compile(r"\*\s*NUMDEN\s*$", re.IGNORECASE)


def _promote_numden_rate(rate_str: str, rate_configs: list) -> list:
    """Promote ``NAME(args)*NUMDEN`` rows to native three-body (no-op otherwise)."""
    if not _TRAILING_NUMDEN_RE.search(rate_str.strip().rstrip(';').strip()):
        return rate_configs
    if len(rate_configs) != 1 or rate_configs[0].get('type') != 'arrhenius':
        logger.warning(
            f"NUMDEN row not in promotable single-Arrhenius form, left unchanged: "
            f"{rate_str}"
        )
        return rate_configs
    rate_configs[0]['type'] = 'three-body'
    return rate_configs


class KPPtoCanteraDictTransformer:
    """
    Parses a Lark Tree and generates a Python dictionary for YAML output.
    Uses dedicated Reader, Extractor and Solver components.
    """

    def __init__(self, root_dir='.', fortran_path=None, parse_compositions=False):
        self.root_dir = root_dir
        self.fortran_path = fortran_path
        self.parse_compositions = parse_compositions

        # Instantiate Components
        self.solver = RateEquationSolver()
        self.fortran_reader = None
        self.kpp_extractor = KPPInlineExtractor()

        self.ro2_species = set()
        self.non_ro2_efficiencies = {}
        self.synthetic_rates_map = {} # Maps original rate strings to synthetic variable names
        self.unrecognized_reactions = []

    def process(self, tree: Tree, progress_callback=None, species_comments=None, reaction_comments=None) -> dict:
        """
        Main entry point for processing the parse tree.
        Orchestrates extracting constants, parsing inline rates, and generating species/reaction lists.

        :param tree: The Lark parse tree.
        :param progress_callback: Optional callable(current, total, description) for progress updates.
        :param species_comments: Optional dict mapping species names to inline comment strings.
        :param reaction_comments: Optional dict mapping reaction labels to inline comment strings.
        """
        if species_comments is None:
            species_comments = {}
        if reaction_comments is None:
            reaction_comments = {}
        self.species_comments = species_comments
        self.reaction_comments = reaction_comments

        # 0. Extract RO2 species (MCM specific peroxy radicals)
        self._load_ro2_species(tree)
        
        # 1. Parse Fortran Constants & Assignments from external file (e.g., constants_mcm.f90)
        f90_path = self.fortran_path
        
        if f90_path and os.path.exists(f90_path):
            # logger.info(f"Parsing Fortran constants from {f90_path}...")
            self.fortran_reader = FortranReader(f90_path)
            self.fortran_reader.read()
            
            # Load constants and assignments into the symbolic solver
            self.solver.load_data(
                self.fortran_reader.constants,
                self.fortran_reader.assignments,
                self.fortran_reader.ordered_vars
            )
        elif f90_path:
             logger.warning(f"Specified Fortran file not found: {f90_path}")
        else:
            logger.debug("Skipping Fortran constants parsing (no file specified).")

        # 2. Extract Inline Rates from KPP Tree (e.g., rate coefficients defined in code blocks)
        # logger.info("Extracting inline rates from KPP...")
        # Get existing definitions to avoid re-processing known variables
        existing_defs = set(self.solver.definitions.keys())
        inline_rates = self.kpp_extractor.extract(tree, existing_defs)
        self.synthetic_rates_map = self.kpp_extractor.synthetic_map
        
        # Load extracted inline rates into the solver
        self.solver.load_data({}, inline_rates)
        
        # 3. Analyze and transform species and reactions
        # logger.info("Analyzing rates...")
        
        species_list = self._find_species(tree)
        # Case-canonicalization map for equation-side species names: WRF .eqn files mix
        # case (lowercase `nume`/`psd1` vs .spc `NUME`/`PSD1`); downstream simulators
        # (ChemMechSim) resolve species case-sensitively.
        self._species_case_map = {sp['name'].lower(): sp['name'] for sp in species_list}
        self._build_ro2_map(species_list) # Calculate efficiencies for RO2 reactions

        # Pass progress callback to _find_reactions
        reactions_list = self._find_reactions(tree, progress_callback)
        
        self._ensure_m_species(species_list) # Ensure third-body 'M' is defined
        species_list = sorted(species_list, key=lambda x: x['name'])

        # Batch8 AIR dereference: the fixed-air species M collides with
        # Cantera's third-body token, so rows still carrying M as a mass-action
        # reactant (bath usage — carrier rows were rewritten to real O2/N2 by
        # wrf_preprocess._deref_air) are promoted to native three-body form:
        # the M tokens become third-body markers backed by the standard carrier
        # set ([M]_eff = [N2]+[O2]+[H2O], every other species 0), which
        # reproduces the WRF integrator's k*prod[M_tokens] exactly. `order`
        # already counts the M reactant. Three-body/falloff/custom rows are
        # excluded by type: their M tokens were added by the transformer above
        # or never existed.
        import re as _re
        try:
            from .wrf_preprocess import _wrf_active
        except ImportError:
            _wrf_active = False
        if _wrf_active:
            for rxn in reactions_list:
                rc = rxn.get('rate-constant') or {}
                eq = rxn.get('equation') or ''
                if rc.get('type', 'arrhenius') != 'arrhenius':
                    continue
                if not _re.search(r"\bM\b", eq):
                    continue
                _head, _, _tail = eq.partition('=>')
                if not _re.search(r"\bM\b", _tail):
                    rxn['equation'] = eq + ' + M'
                rc['type'] = 'three-body'
                rc['efficiencies'] = {'N2': 1.0, 'O2': 1.0, 'H2O': 1.0}
                rc['default-efficiency'] = 0.0
            # M is now a pure third-body token, not a species
            species_list[:] = [s for s in species_list if s['name'] != 'M']

        return {
            'species': species_list,
            'reactions': reactions_list,
        }

    def _load_ro2_species(self, tree: Tree):
        """
        Extracts RO2 species from #INLINE F90_RCONST blocks in the parse tree.
        In MCM, 'RO2' represents a sum of peroxy radicals, used in specific reaction rates.
        """
        found_in_tree = False
        for inline_node in tree.find_data('inline_code'):
            name = ""
            content = ""
            for child in inline_node.children:
                if hasattr(child, 'type') and child.type == 'CNAME':
                    name = child.value
                elif isinstance(child, Tree) and child.data == 'code_content':
                    if child.children:
                        content = child.children[0].value
            
            if name == 'F90_RCONST' and content:
                # logger.debug("Found F90_RCONST block in parse tree. Extracting RO2...")
                self._extract_ro2_from_string(content)
                found_in_tree = True
                break
        
        if not found_in_tree:
            logger.info("RO2 definition not found in parse tree #INLINE blocks.")

    def _extract_ro2_from_string(self, content):
        """
        Parses the Fortran code block to find the 'RO2 = ...' summation definition.
        """
        try:
            match = re.search(r'RO2\s*=\s*(.+)', content, re.IGNORECASE)
            if match:
                lines = content.split('\n')
                definition_str = ""
                found = False
                for line in lines:
                    clean_line = line.split('!')[0].strip()
                    if not clean_line: continue
                    if not found:
                        if re.match(r'^RO2\s*=', clean_line, re.IGNORECASE):
                            found = True; definition_str += clean_line
                    else:
                        # Handle Fortran line continuation ('&')
                        if definition_str.endswith('&'): definition_str = definition_str[:-1] + clean_line
                        else: break
                matches = re.findall(r'ind_([A-Z0-9_]+)', definition_str, re.IGNORECASE)
                self.ro2_species = set(matches)
                logger.debug(f"Found {len(self.ro2_species)} RO2 species.")
        except Exception as e:
            logger.warning(f"Failed to extract RO2: {e}")

    def _build_ro2_map(self, species_list):
        """
        Creates a dictionary of efficiencies for RO2 species.
        Species defined as RO2 get an efficiency of 1.0, others 0.0.
        This is used for reactions where the rate depends on the total RO2 concentration.
        """
        if self.ro2_species:
            all_species_names = {s['name'] for s in species_list}
            ro2_interaction_map = {}
            for name in all_species_names:
                if name == 'M': continue
                if name in self.ro2_species:
                    ro2_interaction_map[name] = 1.0
                else:
                    ro2_interaction_map[name] = 0.0
            self.non_ro2_efficiencies = ro2_interaction_map

    def _find_species(self, tree: Tree) -> list[dict]:
        """
        Traverses the KPP #SPECIES section to collect species names and compositions.
        """
        species_list = []
        for species_node in tree.find_data('species_definition'):
            name = species_node.children[0].value.strip()
            composition = {}
            
            # Check for species composition
            # structure: CNAME ["=" species_composition] ";"
            if self.parse_compositions and len(species_node.children) > 1:
                comp_node = species_node.children[1]
                if isinstance(comp_node, Tree) and comp_node.data == 'species_composition':
                    # Check for "IGNORE" token which indicates variable species
                    is_ignored = False
                    for child in comp_node.children:
                        if hasattr(child, 'type') and child.type == 'IGNORE':
                            is_ignored = True
                            break

                    if not is_ignored:
                        for atom_count in comp_node.find_data('atom_count'):
                            count = 1.0
                            atom_name = ""

                            for child in atom_count.children:
                                if hasattr(child, 'type'):
                                    if child.type == 'NUMBER':
                                        count = float(child.value)
                                    elif child.type == 'CNAME':
                                        atom_name = child.value

                            if atom_name:
                                composition[atom_name] = composition.get(atom_name, 0.0) + count

            sp_dict = {'name': name, 'composition': composition}
            if hasattr(self, 'species_comments') and name in self.species_comments:
                sp_dict['kpp-comment'] = self.species_comments[name]
            species_list.append(sp_dict)

        # Ensure common species exist even if not explicitly defined in the KPP file
        known_species = {s['name'] for s in species_list}
        for extra in ['O2', 'N2', 'H2O', 'M', 'PROD']:
            if extra not in known_species:
                species_list.append({'name': extra, 'composition': {}})
                known_species.add(extra)
        return species_list
    
    def _ensure_m_species(self, species_list):
        m_found = False
        for s in species_list:
            if s['name'] == 'M':
                m_found = True
                break
        if not m_found:
            species_list.append({'name': 'M', 'composition': {}})

    def _find_reactions(self, tree: Tree, progress_callback=None) -> list[dict]:
        """
        Traverses the KPP #EQUATIONS section to build the reaction list.
        This includes resolving rate expressions using the symbolic solver.
        """
        reactions_list = []
        equation_nodes = list(tree.find_data('equation'))
        total_equations = len(equation_nodes)
        
        for i, equation_node in enumerate(equation_nodes):
            if progress_callback:
                progress_callback(i + 1, total_equations, "Processing equations...")
                
            expressions = list(equation_node.find_data('expression'))
            rate_nodes = list(equation_node.find_data('rate'))
            if not rate_nodes: continue
            rate_str_original = rate_nodes[0].children[0].value.strip()

            if len(expressions) != 2: continue

            # Extract Label (e.g., <R1>, or <024:011> from WRF tags)
            label = f"R{i+1}"
            has_source_label = False
            if len(equation_node.children) > 0:
                first = equation_node.children[0]
                # Lark's maybe_placeholders emits None for an absent
                # optional label slot — that is "no label", not str(None).
                if first is not None and not isinstance(first, Tree):
                    label = str(first).replace('<', '').replace('>', '').strip()
                    has_source_label = bool(label)

            # Batch8 reaction ids (WRF-only decision): source-numbered tags
            # `{24:011}` (rewritten to `<24:011>` by the preprocess) become
            # id R024 + note {24:011}; angle labels (cb05 `< R2>`) pass through
            # verbatim; untagged WRF rows fall back to sequential ids.
            rxn_id = None
            tag_note = None
            try:
                from .wrf_preprocess import _wrf_active
            except ImportError:
                _wrf_active = False
            if _wrf_active:
                m = re.match(r'^(\d{1,4})(?::(\w+))?$', label if has_source_label else '')
                if m:
                    rxn_id = f"R{int(m.group(1)):03d}"
                    tag_note = "{" + str(int(m.group(1))) \
                        + (f":{m.group(2)}" if m.group(2) else "") + "}"
                elif has_source_label:
                    rxn_id = label
                else:
                    rxn_id = f"R{i+1:03d}"
            
            if progress_callback:
                 progress_callback(i + 1, total_equations, f"Analyzing {label}")

            initial_reactants = self._process_expression(expressions[0])
            products = self._process_expression(expressions[1])
            reactants_display = self._process_expression(expressions[0], include_ignored=True)
            products_display = self._process_expression(expressions[1], include_ignored=True)

            neg_reactants = [n for n, v in initial_reactants.items() if v < 0]
            if neg_reactants:
                logger.warning(
                    f"{label}: negative reactant stoichiometry for {neg_reactants} "
                    f"cannot be represented in Cantera/ChemMechSim equations (the "
                    f"forward rate law is mass-action over reactants); emitting as-is."
                )

            if not products: products = {'PROD': 1.0}
            if not products_display: products_display = {'PROD': 1.0}
            
            order = sum(initial_reactants.values())
            order_int = int(round(order))
            
            def format_species(species_dict):
                # Negative stoichiometry (KPP net-consumption dialect, e.g.
                # `+0.76 ROR-0.11 PAR`) is emitted as a ` - `-separated term
                # with the absolute coefficient — the form ChemMechSim's
                # equation parser reads as a negative product coefficient.
                case_map = getattr(self, '_species_case_map', {})
                out = ''
                for name, stoich in species_dict.items():
                    name = case_map.get(name.lower(), name)
                    mag = abs(stoich)
                    if mag == 1.0: part = name
                    elif mag.is_integer(): part = f"{int(mag)} {name}"
                    else: part = f"{mag} {name}"
                    if not out:
                        out = f"- {part}" if stoich < 0 else part
                    else:
                        out += f" - {part}" if stoich < 0 else f" + {part}"
                return out

            # Map the original rate string to the synthetic variable name used by the extractor
            rate_var_for_processing = self.synthetic_rates_map.get(rate_str_original, rate_str_original)

            try:
                # Symbolically expand the rate expression for debugging/logging
                expanded_expr = self.solver.get_expanded_expr(rate_var_for_processing)
                # Apply smart expansion to group terms logically for display
                display_terms = self.solver._get_smart_expanded_terms(expanded_expr)
                if len(display_terms) > 1:
                    expanded_rate_str = " + ".join(str(t) for t in display_terms).replace('TEMP', 'T')
                else:
                    expanded_rate_str = str(expanded_expr).replace('TEMP', 'T')
            except Exception:
                expanded_rate_str = "Could not expand expression"

            # Analyze the rate expression to determine reaction type and parameters.
            # Trailing `NAME(...)*coef` multipliers (e.g. GC_PAN_abab(...)*0.67d0)
            # are hoisted to the leading form so the coef reaches the registry.
            rate_str_for_analysis = _hoist_trailing_rate_coef(rate_str_original)
            if rate_str_for_analysis != rate_str_original:
                logger.info(
                    f"{label}: hoisted trailing rate multiplier for registry coef: "
                    f"{rate_str_for_analysis}"
                )
            raw_rate_configs = self.solver.analyze_rate(rate_var_for_processing, rate_str=rate_str_for_analysis)
            
            # Transform raw solver configs into Cantera-compatible dictionaries
            rate_configs = self._transform_rate_configs(raw_rate_configs, order=order_int)
            # `NAME(args)*NUMDEN` rows become native three-body (see helper note)
            rate_configs = _promote_numden_rate(rate_str_original, rate_configs)

            reactant_str_cantera = format_species(initial_reactants)
            product_str_cantera = format_species(products)
            equation_str_cantera = f"{reactant_str_cantera} => {product_str_cantera}"
            kpp_equation_str = f"{format_species(reactants_display)} = {format_species(products_display)}"
            
            logger.debug(f"Processing Reaction {label}: {kpp_equation_str}")

            temp_reactions = []
            generated_equations = []
            
            # Handle multi-channel reactions (e.g. sum of two Arrhenius terms)
            is_multi_channel = len(rate_configs) > 1

            for j, rate_config in enumerate(rate_configs):
                current_equation_str = equation_str_cantera
                current_label = label
                if is_multi_channel:
                    current_label = f"{label} (Channel {j+1})"
                
                # Apply species modifiers (catalysts/third bodies)
                rc_copy = rate_config.copy()
                if 'modifiers' in rc_copy:
                    rc_copy['modifiers'] = rate_config['modifiers'].copy() 
                    lhs, rhs = current_equation_str.split('=>')
                    lhs = lhs.strip(); rhs = rhs.strip()
                    for species, coeff in rc_copy['modifiers'].items():
                        mod_str = f" + {species}"
                        if coeff != 1.0: mod_str = f" + {coeff} {species}"
                        lhs += mod_str; rhs += mod_str
                    current_equation_str = f"{lhs} => {rhs}"
                    del rc_copy['modifiers']

                # Explicitly add 'M' for three-body or falloff reactions if missing
                needs_m = False
                if rc_copy.get('type') == 'three-body' and 'efficiencies' not in rc_copy: needs_m = True
                if 'efficiencies' in rc_copy: needs_m = True; rc_copy['type'] = 'three-body'
                
                if needs_m:
                     if ' M ' not in current_equation_str and not current_equation_str.strip().endswith(' M'):
                         lhs, rhs = current_equation_str.split('=>')
                         lhs = lhs.strip() + " + M"; rhs = rhs.strip() + " + M"
                         current_equation_str = f"{lhs} => {rhs}"

                if rc_copy.get('type') in ['falloff', 'troe', 'simplified-troe']:
                    if '(+M)' not in current_equation_str and '(+ M)' not in current_equation_str and ' M ' not in current_equation_str and not current_equation_str.strip().endswith(' M'):
                         lhs, rhs = current_equation_str.split('=>')
                         lhs = lhs.strip() + " (+M)"; rhs = rhs.strip() + " (+M)"
                         current_equation_str = f"{lhs} => {rhs}"
                    
                    if rc_copy['type'] in ['troe', 'simplified-troe']: rc_copy['type'] = 'falloff'
                    if rc_copy.get('subtype') == 'Lindemann':
                        rc_copy['type'] = 'falloff'
                        if 'Troe' in rc_copy: del rc_copy['Troe']

                # Handle RO2-specific pseudo-third-body logic
                if rc_copy.get('is_ro2_reaction'):
                    if ' M ' not in current_equation_str and not current_equation_str.strip().endswith(' M'):
                         lhs, rhs = current_equation_str.split('=>')
                         lhs = lhs.strip() + " + M"; rhs = rhs.strip() + " + M"
                         current_equation_str = f"{lhs} => {rhs}"
                    rc_copy['type'] = 'three-body'
                    rc_copy['efficiencies'] = self.non_ro2_efficiencies
                    rc_copy['default-efficiency'] = 0.0
                    rc_copy.pop('order', None)  # Let Cantera auto-detect for three-body
                    del rc_copy['is_ro2_reaction']

                # Ensure negative A factors are at the top level for Cantera
                negative_A_flag = False
                if 'negative-A' in rc_copy:
                    negative_A_flag = True
                    del rc_copy['negative-A']
                
                # Check nested falloff limits for negative A
                if rc_copy.get('type') in ['falloff', 'simplified-troe']:
                    low_p = rc_copy.get('low-P-rate-constant', {})
                    high_p = rc_copy.get('high-P-rate-constant', {})
                    if low_p.get('negative-A') or high_p.get('negative-A'):
                        negative_A_flag = True
                        if 'negative-A' in low_p: del low_p['negative-A']
                        if 'negative-A' in high_p: del high_p['negative-A']

                # Batch8: multi-channel splits suffix the id (-a, -b, ...)
                current_id = None
                if rxn_id:
                    current_id = f"{rxn_id}-{chr(97 + j)}" if is_multi_channel else rxn_id

                # Handle unrecognized/complex rates by preserving original info
                if rc_copy.get('is_unrecognized'):
                    rc_copy.pop('is_unrecognized')
                    rxn_dict = {
                        'equation': current_equation_str,
                        'note': f"Unrecognized Chemical Reaction Rate Equation; With Expanded Rate Expression: {expanded_rate_str}",
                        'rate-constant': {
                            'type': 'arrhenius',
                            'A': 0.0, 'b': 0.0, 'Ea': 0.0
                        },
                        'label': current_label,
                        'kpp_equation': kpp_equation_str,
                        'rate_str': rate_str_original,
                        'expanded_rate_str': expanded_rate_str
                    }
                    if kpp_equation_str in self.reaction_comments:
                        rxn_dict['kpp-comment'] = self.reaction_comments[kpp_equation_str]
                else:
                    rxn_dict = {
                        'equation': current_equation_str,
                        'rate-constant': rc_copy,
                        'label': current_label,
                        'orders': initial_reactants,
                        'kpp_equation': kpp_equation_str,
                        'rate_str': rate_str_original,
                        'expanded_rate_str': expanded_rate_str
                    }
                    if negative_A_flag:
                        rxn_dict['negative-A'] = True
                    if kpp_equation_str in self.reaction_comments:
                        rxn_dict['kpp-comment'] = self.reaction_comments[kpp_equation_str]
                if current_id:
                    rxn_dict['id'] = current_id
                    if tag_note:
                        rxn_dict.setdefault('note', tag_note)

                if 'note' in rxn_dict:
                    self.unrecognized_reactions.append({
                        'label': rxn_dict['label'],
                        'equation': rxn_dict['equation'],
                        'note': rxn_dict['note']
                    })

                temp_reactions.append(rxn_dict)
                generated_equations.append(current_equation_str)

            # Check for exact duplicate equations within the same KPP definition
            from collections import Counter
            eq_counts = Counter(generated_equations)
            
            for rxn in temp_reactions:
                eq = rxn['equation']
                # Only mark duplicate if this specific equation string appears multiple times
                if eq_counts[eq] > 1: 
                    rxn['duplicate'] = True
                reactions_list.append(rxn)
                
        return reactions_list

    def _transform_rate_configs(self, info_list, order=None):
        """
        Flattens and normalizes the rate configuration dictionaries from the solver
        into the structure expected by CanteraYamlWriter.
        """
        if not info_list: return []
        
        configs = []
        for info in info_list:
            if info['type'] == 'arrhenius':
                # Handle standard Arrhenius and simple Three-Body (flagged)
                rxn_type = 'three-body' if info.get('params', {}).get('is_three_body') else 'arrhenius'
                A_val = float(info['params']['A'])
                if A_val != A_val:
                    # SymPy nan from zero-rate placeholder steps (e.g. saprc's zero-rate
                    # MOSAIC PCG/OH steps): the chemically correct value is A = 0.
                    A_val = 0.0
                config = {
                    'type': rxn_type,
                    'A': A_val,
                    'b': float(info['params']['b']),
                    'Ea': float(info['params']['Ea_R']),
                    'order': order
                }
                if A_val < 0 or info.get('negative-A'):
                    config['negative-A'] = True

                if 'modifiers' in info: config['modifiers'] = info['modifiers']
                if 'is_ro2_reaction' in info: config['is_ro2_reaction'] = True
                configs.append(config)
                
            elif info['type'] == 'falloff':
                low_A = float(info['params']['low']['A'])
                high_A = float(info['params']['high']['A'])
                
                config = {
                    'type': 'falloff',
                    'low-P-rate-constant': {
                        'A': low_A,
                        'b': float(info['params']['low']['b']),
                        'Ea': float(info['params']['low']['Ea_R'])
                    },
                    'high-P-rate-constant': {
                        'A': high_A,
                        'b': float(info['params']['high']['b']),
                        'Ea': float(info['params']['high']['Ea_R'])
                    },
                    'order': order
                }
                if low_A < 0: config['low-P-rate-constant']['negative-A'] = True
                if high_A < 0: config['high-P-rate-constant']['negative-A'] = True

                if 'troe_params' in info['params'] and info['params']['troe_params']:
                    # Ensure Troe params are floats
                    tp = [float(x) for x in info['params']['troe_params']]
                    config['Troe'] = {'A': tp[0], 'T3': tp[1], 'T1': tp[2], 'T2': tp[3]}
                else:
                    config['subtype'] = 'Lindemann'
                    
                if 'modifiers' in info: config['modifiers'] = info['modifiers']
                configs.append(config)
                
            elif info['type'] == 'simplified-troe':
                low_A = float(info['params']['low']['A'])
                high_A = float(info['params']['high']['A'])
                
                config = {
                    'type': 'simplified-troe',
                    'low-P-rate-constant': {
                        'A': low_A,
                        'b': float(info['params']['low']['b']),
                        'Ea': float(info['params']['low']['Ea_R'])
                    },
                    'high-P-rate-constant': {
                        'A': high_A,
                        'b': float(info['params']['high']['b']),
                        'Ea': float(info['params']['high']['Ea_R'])
                    },
                    'order': order
                }
                if low_A < 0: config['low-P-rate-constant']['negative-A'] = True
                if high_A < 0: config['high-P-rate-constant']['negative-A'] = True

                if 'troe_params' in info['params']:
                    tp = [float(x) for x in info['params']['troe_params']]
                    config['Troe'] = {'A': tp[0], 'T3': tp[1], 'T1': tp[2], 'T2': tp[3]}
                
                if 'modifiers' in info: config['modifiers'] = info['modifiers']
                configs.append(config)

            elif info['type'] == 'three-body':
                # Explicit Three-Body with efficiencies
                A_val = float(info['params']['A'])
                config = {
                    'type': 'three-body',
                    'A': A_val,
                    'b': float(info['params']['b']),
                    'Ea': float(info['params']['Ea_R']),
                    'order': order
                }
                if A_val < 0 or info.get('negative-A'):
                    config['negative-A'] = True

                if 'efficiencies' in info: config['efficiencies'] = info['efficiencies']
                if 'modifiers' in info: config['modifiers'] = info['modifiers']
                configs.append(config)
                
            elif info['type'] == 'zenith-angle-photolysis':
                configs.append({
                    'type': 'zenith-angle-photolysis',
                    'l': float(info['params']['l']),
                    'm': float(info['params']['m']),
                    'n': float(info['params']['n']),
                    'order': order
                })

            elif info['type'] == 'sun-power-photolysis':
                configs.append({
                    'type': 'sun-power-photolysis',
                    'C': float(info['params']['C']),
                    'n': float(info['params']['n']),
                    'order': order
                })

            elif info['type'] == 'sigmoid-branching':
                configs.append({
                    'type': 'sigmoid-branching',
                    'A': float(info['params']['A']),
                    'B': float(info['params'].get('Ea_R', 0.0)) * -1.0, 
                    'C': float(info['params']['C']),
                    'D': float(info['params']['D']),
                    'is_complement': info['params']['is_complement'],
                    'order': order
                })
                
            elif info['type'] == 'tunneling-arrhenius':
                configs.append({
                    'type': 'tunneling-arrhenius',
                    'A': float(info['params']['A']),
                    'b': float(info['params']['b']),
                    'Ea': float(info['params']['Ea']), 
                    'C': float(info['params']['C']),
                    'order': order
                })
                
            elif info['type'] == 'photo':
                # GEOS-Chem photolysis: PHOTOL(N) -> photo type with index
                photo_index = info.get('params', {}).get('photolysis-index')
                cfg = {
                    'type': 'photo',
                    'photolysis-index': photo_index,
                    'order': order,
                }
                configs.append(cfg)

            elif info['type'] == 'custom-rate':
                # Cantera extensible-rate: pass through class name + named params
                class_name = info.get('params', {}).get('class', '?')
                config = {
                    'type': 'custom-rate',
                    'rate_class': class_name,
                    'order': order,
                }
                # Pass all named params from registry (a0, c0, branch, etc.)
                for k, v in info.get('params', {}).items():
                    if k in ('cantera_type', 'class'):
                        continue
                    config[k] = v
                configs.append(config)

            elif info['type'] == 'custom-geoschem':
                func_name = info.get('params', {}).get('function_name', '?')
                func_args = info.get('params', {}).get('args', [])
                sympy_expr = info.get('params', {}).get('sympy_expr', '')
                config = {
                    'type': 'custom-geoschem',
                    'function_name': func_name,
                    'function_args': [float(a) for a in func_args],
                    'order': order,
                }
                if sympy_expr:
                    config['sympy_expr'] = sympy_expr
                configs.append(config)

            elif info['type'] in ['mcm-calculated', 'custom', 'photolysis']:
                 cfg = {
                    'is_unrecognized': True,
                    'type': 'arrhenius', # Fallback
                    'order': order
                 }
                 configs.append(cfg)

        return configs

    def _process_expression(self, expression_node: Tree, include_ignored: bool = False) -> dict:
        """
        Parses a reaction side (reactants or products) from the parse tree.
        Signs between terms are preserved (KPP net-consumption dialect, e.g.
        `+0.76 ROR-0.11 PAR`): a negatively-signed term means net consumption
        of that species, not production. The grammar exposes the operator as
        the ADDOP terminal; without it Lark drops the anonymous +/- literals
        and every term would silently accumulate as positive.
        """
        species_dict = {}
        pending_sign = 1.0
        for child in expression_node.children:
            if isinstance(child, Tree) and child.data == 'term':
                children = child.children
                name = None
                stoich = 1.0
                if not children: continue
                if len(children) == 1:
                    if children[0]: name = children[0].value
                elif len(children) == 2:
                    stoich_val = children[0].value if children[0] else '1.0'
                    if stoich_val:
                        try: stoich = float(stoich_val)
                        except ValueError: pass
                    if children[1]: name = children[1].value

                if name:
                    stoich *= pending_sign
                    pending_sign = 1.0
                    if include_ignored or name.upper() not in ['HV', 'SUN']:
                        species_dict[name] = species_dict.get(name, 0) + stoich
            elif isinstance(child, Token) and child.type == 'ADDOP':
                pending_sign = -1.0 if child.value == '-' else 1.0
        return species_dict