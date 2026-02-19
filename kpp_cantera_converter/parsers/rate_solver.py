import re
import sympy
from sympy import symbols, exp, log, sqrt, cos, sin
import logging
from ..rate_detectors import (
    ArrheniusDetector, ThreeBodyDetector, FalloffDetector, ExplicitThirdBodyDetector,
    ZenithAnglePhotolysisDetector, TunnelingArrheniusDetector, MCMCalculatedDetector, SunPowerPhotolysisDetector,
    SigmoidBranchingDetector
)

logger = logging.getLogger(__name__)

class RateEquationSolver:
    """
    Core Logic for resolving and analyzing chemical reaction rates using Symbolic Mathematics (SymPy).
    
    Responsibilities:
    1. Manages a symbolic environment where variables (rate constants) are defined.
    2. Handles nested variable definitions (e.g., K = A * B, where A and B are expressions).
    3. Recursively expands variables into base terms (Temperature T, Third Body M, etc.).
    4. Dispatches expanded expressions to specific detectors to identify reaction types (Arrhenius, Troe, etc.).
    """
    def __init__(self):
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
        
        self._init_standard_env()

    def _init_standard_env(self):
        """Initialize standard atmospheric components."""
        self.add_assignment('N2', '0.78 * M')
        self.add_assignment('O2', '0.21 * M')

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
            except: return symbols(var_name)
        
        expr = self.definitions[var_name]
        
        base_vars = {self.T, self.M, self.H2O, self.RO2, self.SUN, 
                     symbols('N2'), symbols('O2')}
        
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

    def analyze_all(self):
        """Analyzes all defined variables (used for bulk processing/debugging)."""
        for var_name in self.ordered_vars:
            if var_name in ['N2', 'O2']: continue
            self.analyze_rate(var_name)
        return self.parsed_rates

    def analyze_rate(self, var_name):
        """
        Analyzes a single rate variable:
        1. Expands it symbolically.
        2. Passes the expression to _analyze_sympy_expr for pattern matching.
        3. Caches and returns the result.
        """
        var_name = var_name.upper()
        if var_name in self.parsed_rates:
            return self.parsed_rates[var_name]
            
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
        env = {'M': self.M, 'T': self.T, 'SUN': self.SUN}
        
        # 1. Complex Match (Explicit Third Body interactions)
        # Checks if the expression implies a specific collider interaction globally
        if not expr.is_Mul: 
            for detector in [ExplicitThirdBodyDetector(env)]:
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
                except: pass
            
            # 3. Detect Rate Type for this term
            detectors = [
                ZenithAnglePhotolysisDetector(env),    # Photolysis (Zenith)
                SunPowerPhotolysisDetector(env),       # Basic J-values
                FalloffDetector(env),                  # Troe/Lindemann Falloff
                ThreeBodyDetector(env),                # Standard Arrhenius + M
                SigmoidBranchingDetector(env),         # Complex sigmoid branching
                ArrheniusDetector(env),                # Standard Arrhenius
                TunnelingArrheniusDetector(env),       # Cubic Arrhenius (Tunneling)
                MCMCalculatedDetector(env)             # Catch-all for calculated values
            ]
            
            channel_result = None
            for detector in detectors:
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