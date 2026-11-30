import re
import sympy
from sympy import symbols, exp, log, sqrt, cos, sin
import logging
from ..rate_detectors import (
    EXPRESSION_PREPASS_DETECTORS,
    TERM_DETECTORS,
)
from .function_call_parser import FunctionCall, parse_rate_expression
from .rate_registry import lookup_function
from .rate_registry.heterogeneous import ALL_HET_FUNCTION_NAMES

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Heterogeneous reaction pre-check (runs before SymPy expansion)
# ---------------------------------------------------------------------------
_RE_K_MT = re.compile(r"\bK_MT\s*\(", re.IGNORECASE)
_RE_K_CLD = re.compile(r"\bK_CLD\s*\(", re.IGNORECASE)
# K_MDL (14.8.0 cloud methanediol) is a BARE rate name — the eqn row is
# ``CH2O = MDL : K_MDL;`` with no call parentheses, so the regex must not
# require them (unlike K_MT/K_CLD).
_RE_K_MDL = re.compile(r"\bK_MDL\b", re.IGNORECASE)
_RE_FUNC_NAME = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")
# A bare-variable rate: one Fortran identifier with no call parentheses and
# no numeric value (cb05_sorg_vbs_aq R198 ``rtdat_ae_so2``).
_RE_BARE_NAME = re.compile(r"[A-Za-z_]\w*")


def _is_heterogeneous(rate_str: str) -> bool:
    """Return True if *rate_str* is a heterogeneous/aqueous reaction.

    Checks for K_MT/K_CLD array patterns, known heterogeneous function names
    (from the registry), or the ``State_Het`` catch-all.
    """
    if _RE_K_MT.search(rate_str):
        return True
    if _RE_K_CLD.search(rate_str):
        return True
    if _RE_K_MDL.search(rate_str):
        return True
    for func_name in _RE_FUNC_NAME.findall(rate_str):
        if func_name in ALL_HET_FUNCTION_NAMES:
            return True
    if "State_Het" in rate_str:
        return True
    return False

class RateEquationSolver:
    """
    Core Logic for resolving and analyzing chemical reaction rates using Symbolic Mathematics (SymPy).
    
    Responsibilities:
    1. Manages a symbolic environment where variables (rate constants) are defined.
    2. Handles nested variable definitions (e.g., K = A * B, where A and B are expressions).
    3. Recursively expands variables into base terms (Temperature T, Third Body M, etc.).
    4. Dispatches expanded expressions to specific detectors to identify reaction types (Arrhenius, Troe, etc.).
    """
    def __init__(self, family=None):
        self.family = family
        # Core storage: Maps variable name (Symbol) -> SymPy Expression
        self.definitions = {}
        # Keeps track of the order in which variables were added/defined
        self.ordered_vars = []
        # Stores integer constants used for array index resolution in Fortran-like syntax
        self.constants = {} 
        
        # Cache for analyzed results to avoid re-computation
        self.parsed_rates = {}
        
        # Define Base Symbols used in rate expressions
        self.T = symbols('TEMP', real=True, positive=True) # Temperature
        self.M = symbols('M', real=True, positive=True)    # Third Body Concentration
        self.H2O = symbols('H2O', real=True, positive=True) # Water Vapor
        self.RO2 = symbols('RO2', real=True, positive=True) # Peroxy Radicals Sum
        self.SUN = symbols('SUN', real=True, positive=True) # Sunlight Intensity
        # TROP: carbon-mechanism 0/1 troposphere toggle multiplying rate
        # expressions (carbon.eqn `A*exp(c/T)*TROP`). Folded to 1 — the SUN
        # precedent — so the rows detect as plain Arrhenius; the stratospheric
        # regime is carried by the separate k_Strat host slots (default 0).
        self.TROP = symbols('TROP', real=True)

        # Detector chains bound once to this solver's symbol environment.
        # Dispatch order is the explicit contract from rate_detectors
        # (TERM_DETECTORS / EXPRESSION_PREPASS_DETECTORS; see
        # tests/test_detector_chain_order.py).
        env = {'M': self.M, 'T': self.T, 'SUN': self.SUN}
        self._prepass_detectors = [cls(env) for cls in EXPRESSION_PREPASS_DETECTORS]
        self._term_detectors = [cls(env) for cls in TERM_DETECTORS]

        self._init_standard_env()

    def _init_standard_env(self):
        """Initialize standard atmospheric components."""
        self.add_assignment('N2', '0.78 * M')
        self.add_assignment('O2', '0.21 * M')

        # GEOS-Chem environment variables used by custom rate templates
        # K300_OVER_TEMP = 300/TEMP, used by GC_PAN_acac
        # TEMP_OVER_K300 = TEMP/300, used by JPL falloff templates
        # NUMDEN is equivalent to M for third-body purposes
        self.definitions['K300_OVER_TEMP'] = 300.0 / self.T
        self.definitions['TEMP_OVER_K300'] = self.T / 300.0
        self.definitions['NUMDEN'] = self.M
        # H2O is already defined as a base symbol; register it in definitions
        # so that custom templates referencing H2O expand correctly
        self.definitions['H2O'] = self.H2O

    def load_data(self, constants: dict, assignments: dict, ordered_vars: list = None):
        """
        Loads extracted data (constants and variable assignments) into the solver.
        Typically called with data parsed from Fortran files or KPP inline blocks.
        """
        self.constants.update(constants)
        
        for name, expr_str in assignments.items():
            self.add_assignment(name, expr_str)
            
        if ordered_vars:
            # Merge ordered vars, maintaining order but avoiding duplicates
            for v in ordered_vars:
                if v not in self.ordered_vars:
                    self.ordered_vars.append(v)

    def add_assignment(self, name, expr_str):
        """
        Parses a string assignment (e.g., "K = 2.0E-12 * EXP(-1000/T)") and stores it as a SymPy expression.
        """
        name = name.upper()
        if name in self.definitions: return 

        cleaned_expr = self._preprocess_expr(expr_str)
        
        try:
            # Define local context for SymPy parsing, mapping strings to Symbols/Functions
            local_dict = {
                'TEMP': self.T,
                'T': self.T,
                'M': self.M,
                'H2O': self.H2O,
                'RO2': self.RO2,
                'SUN': self.SUN,
                'TROP': self.TROP,
                'EXP': exp,
                'LOG': log,
                'LOG10': lambda x: log(x)/log(10), # Conversion to natural log
                'SQRT': sqrt,
                'COS': cos,
                'SIN': sin
            }
            
            sym_expr = sympy.sympify(cleaned_expr, locals=local_dict)
            self.definitions[name] = sym_expr
            
            if name not in self.ordered_vars:
                self.ordered_vars.append(name)
                
        except Exception as e:
            logger.warning(f"Failed to sympify assignment: {name} = {expr_str}. Error: {e}")

    def _preprocess_expr(self, expr_str):
        """
        Prepares a Fortran/KPP expression string for SymPy parsing.
        - Converts Fortran scientific notation (D-12 -> E-12).
        - Resolves array accesses (e.g., J(1) -> J_1) using loaded constants.
        """
        s = expr_str.upper()
        s = s.replace('D-', 'E-').replace('D+', 'E+')
        s = re.sub(r'(\d)D(\d)', r'\1E\2', s)
        
        protected_funcs = {'EXP', 'LOG', 'LOG10', 'SQRT', 'COS', 'SIN'}
        
        def replace_array(match):
            name = match.group(1)
            arg = match.group(2)
            if name in protected_funcs:
                return f"{name}({arg})"
            
            if arg.isdigit():
                return f"{name}_{arg}"
            
            if arg in self.constants:
                return f"{name}_{self.constants[arg]}"
                
            return f"{name}_{arg}"

        # Regex to find array calls like ARR(INDEX)
        s = re.sub(r'([A-Z0-9_]+)\s*\(\s*([A-Z0-9_]+)\s*\)', replace_array, s)
        return s

    def get_expanded_expr(self, var_name):
        """
        Recursively expands a variable definition until it is expressed only in terms of
        base variables (T, M, SUN, etc.) or unknown symbols.
        """
        var_name = var_name.upper()
        if var_name not in self.definitions:
            try: return sympy.sympify(var_name)
            except Exception: return symbols(var_name)
        
        expr = self.definitions[var_name]
        
        base_vars = {self.T, self.M, self.H2O, self.RO2, self.SUN,
                     self.TROP, symbols('N2'), symbols('O2')}
        
        # Don't expand N2 and O2 back to M, keep them distinct if needed, 
        # though standard env defines them as fraction of M.
        exclude = {symbols('N2'), symbols('O2')}
        
        # Iterative substitution to handle nested definitions (Limit depth to avoid infinite loops)
        for _ in range(10): 
            free_syms = expr.free_symbols
            to_subs = {}
            expanded_something = False
            for sym in free_syms:
                if sym in exclude: continue
                if sym in base_vars: continue
                
                name = str(sym)
                if name in self.definitions:
                    to_subs[sym] = self.definitions[name]
                    expanded_something = True
            
            if not expanded_something: break
            expr = expr.xreplace(to_subs)
            
        return expr

    def resolve_geoschem_rate(self, rate_str: str) -> list | None:
        """Try to resolve a rate expression using GEOS-Chem function registry.

        Returns a list of rate-config dicts (compatible with transformer's
        ``_transform_rate_configs``) if the expression is a GEOS-Chem function
        call, or ``None`` if it is not (so the caller falls through to the
        existing SymPy path).

        Parameters
        ----------
        rate_str :
            Raw rate expression string, e.g. ``"GCARR_ac(3.00d-12, -1500.0d0)"``.

        Returns
        -------
        list[dict] | None
            A list of channel dicts when resolved, ``None`` otherwise.
        """
        if _is_heterogeneous(rate_str):
            try:
                parsed = parse_rate_expression(rate_str)
            except (ValueError, IndexError):
                parsed = None
            if parsed is None:
                # A bare registered het name with no call parens — the 14.8.0
                # cloud row ``CH2O = MDL : K_MDL;``.  Synthesize the call so
                # the registry owns it; otherwise the name falls through to
                # SymPy and gets minted as a pseudo-species on both equation
                # sides (the corrupt fallback seen in the 14.8.0 assessment).
                bare = rate_str.strip().rstrip(";").strip()
                if _RE_BARE_NAME.fullmatch(bare) \
                        and bare in ALL_HET_FUNCTION_NAMES:
                    parsed = {
                        "type": "function_calls",
                        "calls": [FunctionCall(name=bare, args=[])],
                        "operator": None,
                    }
                else:
                    return None
            if parsed["type"] != "function_calls":
                return None

            channels: list[dict] = []
            for call in parsed["calls"]:
                resolved = self._resolve_call(call, heterogeneous=True)
                if resolved is None:
                    return None
                channels.extend(resolved)

            return channels if channels else None

        # --- Gas-phase path (existing logic) ---
        try:
            parsed = parse_rate_expression(rate_str)
        except (ValueError, IndexError):
            # A bare-variable rate (single identifier: no parentheses, not
            # numeric — e.g. WRF cb05_sorg_vbs_aq R198's host-injected
            # "rtdat_ae_so2") raises inside parse_rate_expression's constant
            # branch. Give the registry a chance to own the bare name before
            # falling through to SymPy, which would misread the variable as a
            # pseudo-species and duplicate it onto both equation sides.
            bare = rate_str.strip().rstrip(";").strip()
            if _RE_BARE_NAME.fullmatch(bare):
                try:
                    registered = lookup_function(bare, [], family=self.family)
                except ValueError:
                    registered = None
                if registered is not None:
                    logger.warning(
                        "Rate %r is a bare host-supplied variable with no "
                        "closed form; using registered fixed placeholder %r "
                        "(provenance in parsers/rate_registry/wrf.py)",
                        bare, registered,
                    )
                parsed = {
                    "type": "function_calls",
                    "calls": [FunctionCall(name=bare, args=[])],
                    "operator": None,
                }
            else:
                parsed = None
        if parsed is None:
            return None

        # --- Photolysis: PHOTOL(N) ---
        if parsed["type"] == "photolysis":
            return [{
                "type": "photo",
                "params": {"photolysis-index": parsed["index"]},
            }]

        # --- Simple constant (not a function call) ---
        if parsed["type"] == "constant":
            return None

        # --- Function call(s) ---
        if parsed["type"] == "function_calls":
            channels: list[dict] = []
            for call in parsed["calls"]:
                resolved = self._resolve_call(call)
                if resolved is None:
                    return None
                channels.extend(resolved)

            return channels if channels else None

        return None  # Unknown parse type

    def _resolve_call(self, call, *, heterogeneous: bool = False) -> list[dict] | None:
        """Resolve one parsed function call through the rate registry.

        Shared by the heterogeneous and gas-phase paths of
        resolve_geoschem_rate.  Returns the call's channel dicts (always at
        least one), or ``None`` when the function is unknown so the caller
        falls through to SymPy analysis.
        """
        if heterogeneous:
            # raw_args carries SR_MW(ind_X) species names and .TRUE./.FALSE.
            # flags the uptake extractors merge; non-numeric args are dropped
            numeric_args = [a for a in call.args if a is not None]
            try:
                result = lookup_function(
                    call.name, numeric_args,
                    raw_args=getattr(call, "raw_args", None), family=self.family)
            except ValueError:
                logger.warning("Unknown heterogeneous rate function: %s", call.name)
                return None
        else:
            try:
                result = lookup_function(
                    call.name, call.args,
                    raw_args=getattr(call, "raw_args", None),
                    coef=getattr(call, "coef", 1.0), family=self.family)
            except ValueError:
                logger.warning(
                    "Unknown GEOS-Chem rate function: %s — "
                    "falling through to SymPy analysis",
                    call.name,
                )
                return None

        # Multi-channel returns (list from extract_params, e.g. ARRPLUS_*):
        # every channel goes through the normalizer verbatim -- the
        # custom-rate/custom shaping below applies to single results only.
        if isinstance(result, list):
            return [self._normalize_geoschem_result(ch) for ch in result]

        ct = result.get("cantera_type", "custom")

        if ct == "custom-rate":
            # Extensible-rate class with named params for the writer
            params = {"class": result.get("class", call.name)}
            for k, v in result.items():
                if k in ("cantera_type", "class"):
                    continue
                params[k] = v
            return [{"type": "custom-rate", "params": params}]

        if heterogeneous or ct in ("arrhenius", "falloff", "three-body"):
            return [self._normalize_geoschem_result(result)]

        if ct == "custom" and "sympy_expr" in result:
            # Expand into SymPy and analyze with existing detectors
            return [self._analyze_geoschem_custom(result)]

        # Fallback for custom functions
        return [{
            "type": "custom-geoschem",
            "params": {
                "function_name": result.get("function_name", call.name),
                "args": result.get("args", []),
                "sympy_expr": "",
            },
        }]

    # ------------------------------------------------------------------
    # Internal helpers for GEOS-Chem integration
    # ------------------------------------------------------------------

    def _normalize_geoschem_result(self, registry_result: dict) -> dict:
        """Convert a registry result dict to the format expected by the transformer.

        Registry format (e.g.):
            {"cantera_type": "arrhenius", "A": ..., "b": ..., "Ea": ...}

        Transformer/solver format:
            {"type": "arrhenius", "params": {"A": ..., "b": ..., "Ea_R": ...}}
        """
        ct = registry_result["cantera_type"]

        if ct == "arrhenius":
            params = {
                    "A": float(registry_result["A"]),
                    "b": float(registry_result["b"]),
                    "Ea_R": float(registry_result["Ea"]),
                }
            result = {"type": "arrhenius", "params": params}
            if registry_result.get("negative-A"):
                result["negative-A"] = True
            return result

        if ct == "three-body":
            # WRF third-body laws (e.g. cbmz ARR3MS): same A/b/Ea shape as
            # arrhenius, emitted with the three-body type so ChemMechSim's
            # wrf_chem_handlers parse them with default-efficiency support.
            return {
                "type": "three-body",
                "params": {
                    "A": float(registry_result["A"]),
                    "b": float(registry_result["b"]),
                    "Ea_R": float(registry_result["Ea"]),
                },
            }

        if ct == "falloff":
            low = registry_result["low"]
            high = registry_result["high"]
            troe = registry_result.get("Troe", {})
            troe_params = None
            if troe:
                troe_params = [
                    float(troe.get("A", 0.0)),
                    float(troe.get("T3", 1e-30)),
                    float(troe.get("T1", 1e30)),
                    float(troe.get("T2", 1e30)),
                ]
            return {
                "type": "simplified-troe" if troe else "falloff",
                "params": {
                    "low": {
                        "A": float(low["A"]),
                        "b": float(low["b"]),
                        "Ea_R": float(low["Ea"]),
                    },
                    "high": {
                        "A": float(high["A"]),
                        "b": float(high["b"]),
                        "Ea_R": float(high["Ea"]),
                    },
                    "troe_params": troe_params,
                },
            }

        # Fallback for other types
        return {"type": "custom", "params": registry_result}

    def _analyze_geoschem_custom(self, registry_result: dict) -> dict:
        """Return a custom-geoschem rate config directly, bypassing the detector chain.

        GEOS-Chem custom rate functions have non-standard forms that the
        existing Arrhenius/Falloff/etc. detectors cannot recognize. Instead of
        expanding to SymPy and hoping for a match, we return the function
        metadata directly so the writer can emit a placeholder with the
        original function call preserved.
        """
        return {
            "type": "custom-geoschem",
            "params": {
                "function_name": registry_result.get("function_name", "?"),
                "args": registry_result.get("args", []),
                "sympy_expr": registry_result.get("sympy_expr", ""),
            },
        }

    def analyze_all(self):
        """Analyzes all defined variables (used for bulk processing/debugging)."""
        for var_name in self.ordered_vars:
            if var_name in ['N2', 'O2']: continue
            self.analyze_rate(var_name)
        return self.parsed_rates

    def analyze_rate(self, var_name, rate_str: str = None):
        """
        Analyzes a single rate variable:
        1. If *rate_str* is provided, first try GEOS-Chem function resolution.
        2. Expands it symbolically.
        3. Passes the expression to _analyze_sympy_expr for pattern matching.
        4. Caches and returns the result.

        Parameters
        ----------
        var_name :
            Symbolic variable name (e.g. ``"K1"``) used as cache key.
        rate_str :
            Optional raw rate expression string (e.g.
            ``"GCARR_ac(3.00d-12, -1500.0d0)"``).  When supplied, the GEOS-Chem
            function registry is consulted first.

        Returns
        -------
        list[dict]
            A list of rate-config channel dicts.
        """
        var_name = var_name.upper()
        if var_name in self.parsed_rates:
            return self.parsed_rates[var_name]

        # --- Try GEOS-Chem function-call resolution first ---
        if rate_str is not None:
            geo_result = self.resolve_geoschem_rate(rate_str)
            if geo_result is not None:
                self.parsed_rates[var_name] = geo_result
                return geo_result

        # --- Fall through to existing SymPy-based analysis ---
        expr = self.get_expanded_expr(var_name)
        result = self._analyze_sympy_expr(expr)
        
        # If no standard form is detected, fallback to 'custom' type
        if not result:
             s = str(expr).replace('TEMP', 'T')
             result = [{'type': 'custom', 'expr': s}]
             
        self.parsed_rates[var_name] = result
        return result

    def _analyze_sympy_expr(self, expr):
        """
        Detects reaction types from a SymPy expression.
        Handles multi-term expressions (e.g., A + B) as separate reaction channels.
        """
        channels = []

        # Fold the carbon-mechanism TROP toggle to 1 before detection so
        # `A*exp(c/T)*TROP` reads as plain Arrhenius (SUN-precedent; the
        # modifier path would otherwise promote TROP into the equation).
        if expr.has(self.TROP):
            expr = expr.xreplace({self.TROP: sympy.Integer(1)})

        # 1. Complex Match (Explicit Third Body interactions)
        # Checks if the expression implies a specific collider interaction globally
        if not expr.is_Mul:
            for detector in self._prepass_detectors:
                res = detector.detect(expr)
                if res:
                    if 'implicit_reactants' in res:
                        if 'modifiers' not in res: res['modifiers'] = {}
                        for ir in res['implicit_reactants']: res['modifiers'][ir] = 1.0
                        del res['implicit_reactants']
                    return [res]

        # 2. Split expression into additive terms (Channels)
        # Uses smart expansion to separate terms like "k_arrhenius + k_falloff"
        final_terms = self._get_smart_expanded_terms(expr)
            
        all_terms_valid = True
        
        for term in final_terms:
            modifiers = {}
            cleaned_term = term
            
            # Extract multiplicative modifiers (e.g., Species Concentration) from the rate term
            free_syms = term.free_symbols
            potential_modifiers = [s for s in free_syms if s not in [self.T, self.SUN, self.M]]
            
            for sym in potential_modifiers:
                is_ro2 = (sym == self.RO2)
                try:
                    # Check if the term is linear in this symbol (coeff * sym)
                    poly = sympy.Poly(cleaned_term, sym)
                    if poly.degree() == 1:
                        coeff = poly.coeff_monomial(sym)
                        # Ensure the coefficient itself doesn't depend on the symbol (linearity check)
                        if not coeff.has(sym):
                            if is_ro2: modifiers['is_ro2_reaction'] = True
                            else: modifiers[str(sym)] = 1.0
                            cleaned_term = coeff
                except Exception: pass
            
            # 3. Detect Rate Type for this term (chain order is the
            # rate_detectors contract: photolysis -> M-dependent forms ->
            # Arrhenius variants -> MCM catch-all)
            channel_result = None
            for detector in self._term_detectors:
                res = detector.detect(cleaned_term)
                if res:
                    channel_result = res
                    break
            
            if channel_result:
                if modifiers:
                    if 'modifiers' not in channel_result: channel_result['modifiers'] = {}
                    for k, v in modifiers.items():
                        if k == 'is_ro2_reaction': channel_result['is_ro2_reaction'] = True
                        else: channel_result['modifiers'][k] = v
                channels.append(channel_result)
            else:
                all_terms_valid = False
                break
        
        if all_terms_valid and channels:
            return channels
        else:
            return None

    def _get_smart_expanded_terms(self, expr):
        """
        Smart Expansion Strategy:
        Partially expands the expression to identify additive terms (reaction channels),
        without causing a combinatorial explosion for complex nested products.
        
        Example: (A+B)*(C+D) might be kept as is if complex, or expanded to AC+AD+BC+BD
        if simple enough to be individual Arrhenius terms.
        """
        def estimate_expansion_size(term):
            if not term.is_Mul:
                return 1, False
            count = 1
            has_scalar_in_add = False
            for arg in term.args:
                if arg.is_Add:
                    count *= len(arg.args)
                    if any(a.is_Number for a in arg.args):
                        has_scalar_in_add = True
            return count, has_scalar_in_add

        if expr.is_Add:
            pending_terms = list(expr.as_ordered_terms())
        else:
            pending_terms = [expr]
            
        final_terms = []
        
        while pending_terms:
            term = pending_terms.pop(0)
            # Check if term is a product containing sums: k * (1 + 0.6)
            is_mul_with_add = term.is_Mul and any(arg.is_Add for arg in term.args)
            
            if is_mul_with_add:
                size, has_scalar = estimate_expansion_size(term)
                # Heuristic: Expand if it involves scalars (likely coefficients) 
                # or if the resulting expansion is small (< 20 terms).
                if has_scalar or size < 20:
                    expanded = term.expand()
                    if expanded.is_Add:
                        pending_terms.extend(list(expanded.as_ordered_terms()))
                        continue
                    else:
                        term = expanded
            final_terms.append(term)
        return final_terms