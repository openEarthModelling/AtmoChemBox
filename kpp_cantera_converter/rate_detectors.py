import sympy
from sympy import log, exp, simplify, limit, oo, symbols, Function, cos
from typing import ClassVar

class RateDetector:
    """Base class for rate equation pattern detectors.

    Dispatch-order contract: every detector in the per-term chain carries a
    ``priority`` ClassVar; the chain runs first-match-wins in ascending
    priority order (see ``TERM_DETECTORS`` at the bottom of this module).
    The order is semantic, not stylistic -- ThreeBody/Falloff must see an
    expression before ArrheniusDetector or M-dependent rates misclassify as
    plain Arrhenius (converter CLAUDE.md Gotcha #1).  When adding a detector
    to the chain, set its priority relative to its neighbours; the chain
    test (tests/test_detector_chain_order.py) fails if the list order and
    the priorities disagree.
    """
    #: lower = dispatched earlier; unset sorts after every explicit priority
    priority: ClassVar[int] = 10**6

    def __init__(self, env):
        self.M = env.get('M')
        self.T = env.get('T')
        self.SUN = env.get('SUN')

    def detect(self, expr):
        """
        Attempts to match the expression to a specific rate form.
        Returns a dictionary with 'type' and 'params' if successful, else None.
        """
        raise NotImplementedError

class ArrheniusDetector(RateDetector):
    # plain Arrhenius: must run AFTER the M-dependent forms (ThreeBody,
    # Falloff) or they collapse to their M-less factor
    priority: ClassVar[int] = 60

    """
    Detects standard Arrhenius form: k = A * T^b * exp(-Ea/RT)
    Steps:
    1. Check for absence of 'M' (Third Body).
    2. Analyze log(k) to linearize the parameters: ln(k) = ln(A) + b*ln(T) - Ea/R * (1/T).
    3. Extract coefficients for 1/T (Ea/R) and ln(T) (b).
    """
    def detect(self, expr):
        # Arrhenius cannot depend on M (unless stripped by ThreeBodyDetector)
        if self.M is not None and expr.has(self.M):
            return None

        # Determine sign of the expression
        # Substitute T=300 to check sign to handle negative pre-exponential factors
        try:
            check_val = expr.subs({self.T: 300})
            if check_val.free_symbols:
                # If expression still has symbols (other than T, M), it might be complex/unresolved
                return None
            
            val = float(check_val)
            sign = 1.0 if val > 0 else -1.0
        except:
            sign = 1.0

        # Work with absolute value for log analysis
        abs_expr = expr * sign

        try:
            # Linearize: ln(k) = ln(A) + b*ln(T) - Ea/R * (1/T)
            log_k = log(abs_expr).expand(force=True)
            
            # Extract Ea/R from coefficient of 1/T
            neg_Ea_R = log_k.coeff(1/self.T)
            Ea_R = -neg_Ea_R
            
            # Extract b from coefficient of log(T)
            b = log_k.coeff(log(self.T))
            
            # Verify the remainder is a constant (log A)
            log_A_expr = simplify(log_k - b * log(self.T) - (neg_Ea_R / self.T))
            if log_A_expr.has(self.T):
                return None
                
            A_abs = exp(log_A_expr)
            A = float(A_abs) * sign
            
            return {
                'type': 'arrhenius',
                'params': {
                    'A': A,
                    'b': float(b),
                    'Ea_R': float(Ea_R)
                }
            }
        except Exception:
            return None

class ZenithAnglePhotolysisDetector(RateDetector):
    priority: ClassVar[int] = 10
    """
    Detects Zenith Angle Photolysis form (originally MCM): J = l * (cos(zenith)**m) * exp(-n/cos(zenith))
    Uses mathematical analysis of log(J) similar to ArrheniusDetector.
    """
    def detect(self, expr):
        # Structure: l * (term)**m * exp(-n * (1/term))
        # where term = cos(zenith)
        
        # Identify the 'term' which is cos(zenith)
        atoms = expr.atoms(Function)
        cos_zenith = None
        for a in atoms:
            if str(a.func) == 'cos':
                cos_zenith = a
                break
        
        if cos_zenith is None:
            return None
            
        try:
            # log(J) = log(l) + m * log(cos_z) - n * (1/cos_z)
            log_J = log(expr).expand(force=True)
            
            # Extract n: coefficient of 1/cos_z
            neg_n = log_J.coeff(1/cos_zenith)
            n = -neg_n
            
            # Extract m: coefficient of log(cos_z)
            m = log_J.coeff(log(cos_zenith))
            
            # Remainder is log(l)
            log_l = simplify(log_J - m * log(cos_zenith) - neg_n * (1/cos_zenith))
            if log_l.has(cos_zenith):
                return None
                
            l = exp(log_l)
            
            return {
                'type': 'zenith-angle-photolysis',
                'params': {
                    'l': float(l),
                    'm': float(m),
                    'n': float(n)
                }
            }
        except Exception:
            return None

class TunnelingArrheniusDetector(RateDetector):
    # cubic Arrhenius with tunneling correction; after plain Arrhenius so
    # the exact A*T^b*exp(-Ea/T) forms match their simpler class first
    priority: ClassVar[int] = 70
    """
    Detects Cubic Arrhenius form (with Tunneling correction): k = A * exp(B/T) * exp(C/T^3)
    Corresponds to 'tunneling-arrhenius' type.
    """
    def detect(self, expr):
        if self.M is not None and expr.has(self.M): return None
        
        try:
            # log(k) = log(A) + B/T + C/T^3
            log_k = log(expr).expand(force=True)
            
            # Robustly find C (coefficient of T^-3)
            # Iterate terms because SymPy coeff might fail for T**-3 vs 1/T**3 nuances
            terms = log_k.as_ordered_terms()
            C = 0.0
            B = 0.0
            b = 0.0
            
            remaining_terms = []
            
            for term in terms:
                # Pattern match: c * T**n
                c, n = term.as_coeff_exponent(self.T)
                
                if abs(n + 3.0) < 1e-6: # n is approx -3
                    C += float(c)
                elif abs(n + 1.0) < 1e-6: # n is approx -1 -> B/T
                    B += float(c)
                elif abs(n) < 1e-6: # n is 0 -> log(A) part?
                    if term.has(log(self.T)):
                        # This is b * log(T)
                        b_coeff = term.coeff(log(self.T))
                        b += float(b_coeff)
                        # The rest might be part of log(A)
                        rem = term - b_coeff * log(self.T)
                        remaining_terms.append(rem)
                    else:
                        remaining_terms.append(term)
                else:
                    remaining_terms.append(term)

            if C == 0: 
                return None
            
            # Reconstruct log(A)
            if not remaining_terms:
                log_A = 0 
            else:
                log_A = sum(remaining_terms)
            
            if isinstance(log_A, (int, float)):
                pass 
            elif log_A.has(self.T):
                 return None
            
            A = exp(log_A)
            
            # Map B to -Ea/R (standard Arrhenius notation)
            Ea = -B
            
            return {
                'type': 'tunneling-arrhenius',
                'params': {
                    'A': float(A),
                    'b': float(b),
                    'Ea': float(Ea),
                    'C': float(C)
                }
            }
        except Exception as e:
            return None

class SunPowerPhotolysisDetector(RateDetector):
    priority: ClassVar[int] = 20
    """
    Detects simple photolysis rates: k = C * SUN**n or k = C * SUN
    Maps to 'sun-power-photolysis' custom rate.
    """
    def detect(self, expr):
        if self.SUN is None:
            # Fallback to name search if SUN not in env
            if not str(expr).find('SUN') >= 0:
                return None
            SUN = symbols('SUN')
        else:
            SUN = self.SUN
            
        try:
            if not expr.has(SUN):
                return None
                
            log_k = log(expr).expand(force=True)
            
            n = log_k.coeff(log(SUN))
            if n == 0:
                # Might be k = A * SUN, where log(k) = log(A) + log(SUN)
                # coeff of log(SUN) should be 1
                pass
                
            log_A = simplify(log_k - n * log(SUN))
            
            if log_A.has(SUN):
                return None
                
            A = exp(log_A)
            
            return {
                'type': 'sun-power-photolysis',
                'params': {
                    'C': float(A),
                    'n': float(n)
                }
            }
        except Exception:
            return None

class MCMCalculatedDetector(RateDetector):
    # catch-all: accepts anything, so it must be the LAST detector in the
    # per-term chain -- everything after it would be dead code
    priority: ClassVar[int] = 100
    """
    Fallback detector. Returns a 'calculated' type with the raw equation string.
    """
    def detect(self, expr):
        s = str(expr)
        s = s.replace('TEMP', 'T')
        
        return {
            'type': 'calculated', # Renamed from mcm-calculated
            'params': {
                'equation': s
            }
        }

class SigmoidBranchingDetector(RateDetector):
    priority: ClassVar[int] = 50
    """
    Detects Sigmoid Branching forms (Type 1 & 2) involving sigmoid-like temperature dependence.
    Type 1: k = k_arr * (1 / (1 + C * exp(D/T)))
    Type 2: k = k_arr * (1 - 1 / (1 + C * exp(D/T)))
    """
    def detect(self, expr):
        # We search for a Pow(..., -1) where base is Add(1, C*exp(D/T))
        
        def analyze_denom_term(term):
            try:
                log_term = log(term).expand(force=True)
                D = log_term.coeff(1/self.T)
                log_C = simplify(log_term - D/self.T)
                if log_C.has(self.T): return None
                C = exp(log_C)
                return float(C), float(D)
            except:
                return None

        if expr.is_Mul:
            args = expr.args
        else:
            args = [expr]
            
        denom_part = None
        arrhenius_part_args = []
        
        for arg in args:
            # Check for (1 + ...)**-1
            if arg.is_Pow and arg.exp == -1:
                base = arg.base
                if base.is_Add:
                    rest = None
                    if 1 in base.args:
                        rest = base - 1
                    elif 1.0 in base.args:
                        rest = base - 1.0
                    
                    if rest is not None:
                        params = analyze_denom_term(rest)
                        if params:
                            denom_part = params
                            continue
            
            arrhenius_part_args.append(arg)
            
        if denom_part:
            C, D = denom_part
            X_expr = C * exp(D / self.T)
            
            rem_expr = sympy.Mul(*arrhenius_part_args)
            
            # Check Type 1: k = k_arr * [1/(1+X)]
            arr_det = ArrheniusDetector({'T': self.T}) 
            res_arr = arr_det.detect(rem_expr)
            if res_arr:
                return {
                    'type': 'sigmoid-branching',
                    'params': {
                        'A': res_arr['params']['A'],
                        'b': res_arr['params']['b'],
                        'Ea_R': res_arr['params']['Ea_R'],
                        'C': C, 'D': D,
                        'is_complement': False
                    }
                }
                
            # Check Type 2: k = k_arr * [X / (1+X)] -> rem_expr = k_arr * X
            # So potential_k_arr = rem_expr / X
            potential_k_arr = simplify(rem_expr / X_expr)
            res_arr_2 = arr_det.detect(potential_k_arr)
            if res_arr_2:
                return {
                    'type': 'sigmoid-branching',
                    'params': {
                        'A': res_arr_2['params']['A'],
                        'b': res_arr_2['params']['b'],
                        'Ea_R': res_arr_2['params']['Ea_R'],
                        'C': C, 'D': D,
                        'is_complement': True
                    }
                }
        
        return None

class ThreeBodyDetector(RateDetector):
    # plain Arrhenius * M; must run before ArrheniusDetector (which would
    # match only the M-less factor) but after FalloffDetector
    priority: ClassVar[int] = 40
    """
    Detects standard Three-Body reaction: k = [M] * k_arrhenius
    """
    def detect(self, expr):
        if self.M is None: return None
        
        # Check linearity in M
        coeff_M = expr.coeff(self.M)
        if coeff_M == 0:
            return None
            
        # Ensure the rest does not contain M
        if coeff_M.has(self.M):
            return None
            
        if simplify(expr - coeff_M * self.M) != 0:
            return None
            
        # Analyze the coefficient as Arrhenius
        arr_detector = ArrheniusDetector({'M': self.M, 'T': self.T})
        result = arr_detector.detect(coeff_M)
        
        if result:
            result['params']['is_three_body'] = True
            result['type'] = 'arrhenius' # Tagged as Arrhenius but with 3-body flag
            return result
            
        return None

class FalloffDetector(RateDetector):
    # M-limits (M->0, M->oo) classify Troe/Lindemann; must run before both
    # ThreeBodyDetector and ArrheniusDetector see the expression
    priority: ClassVar[int] = 30
    """
    Detects Falloff forms (Lindemann, Troe) by analyzing limits as M->0 and M->inf.
    """
    def detect(self, expr):
        if self.M is None or not expr.has(self.M):
            return None

        # Optimization: Polynomials in M diverge at infinity, so cannot be saturating Falloff curves.
        if expr.is_polynomial(self.M):
            return None

        try:
            # 1. Calculate high-pressure limit: k_inf = limit(k, M->oo)
            k_inf = limit(expr, self.M, oo)
            if k_inf == 0 or k_inf == oo or k_inf.has(self.M):
                return None
                
            # 2. Calculate low-pressure limit: k_0_val = limit(k/M, M->0)
            k_0_val = limit(expr / self.M, self.M, 0)
            if k_0_val == 0 or k_0_val == oo or k_0_val.has(self.M):
                return None
                
            # 3. Formulate ideal Lindemann function
            k_lind = k_0_val * self.M * k_inf / (k_0_val * self.M + k_inf)
            F = simplify(expr / k_lind)
            
            # Check for Lindemann (F=1)
            if F == 1:
                return self._package_result(k_0_val, k_inf, subtype='Lindemann')
                
            # Check for Troe
            # M_center = k_inf / k0
            M_center = k_inf / k_0_val
            Fc_expr = simplify(F.subs(self.M, M_center))
            
            # --- Simplified Troe Check ---
            # Simplified Troe formula: log10(F) = log10(Fc) / (1 + (log10(Pr)/N)^2)
            try:
                from sympy import log
                ln10 = log(10)
                
                Pr = self.M / M_center
                
                log10_Fc = log(Fc_expr) / ln10
                N = 0.75 - 1.27 * log10_Fc
                log10_Pr = log(Pr) / ln10
                
                exponent = log10_Fc / (1 + (log10_Pr / N)**2)
                F_simplified = 10**exponent
                
                # Check numerical match if symbolic match fails
                diff = simplify(F - F_simplified)
                
                is_match = False
                if diff == 0:
                    is_match = True
                elif diff.is_number and abs(float(diff)) < 1e-10:
                    is_match = True
                else:
                     # Numerical probe
                     try:
                         val = diff.subs({self.M: 1e18, self.T: 300.0})
                         if val.is_number and abs(float(val)) < 1e-7:
                             is_match = True
                     except:
                         pass

                if is_match:
                    res = self._package_result(k_0_val, k_inf)
                    if res:
                        res['type'] = 'simplified-troe'
                        # Extract Fc parameters
                        if Fc_expr.is_constant():
                            res['params']['troe_params'] = [float(Fc_expr), 1e-30, 1e30, 1e30]
                        else:
                            val = float(Fc_expr.subs(self.T, 300))
                            res['params']['troe_params'] = [val, 1e-30, 1e30, 1e30]
                        return res
            except Exception:
                pass

            # --- Fallback to Standard Troe approximation structure check ---
            try:
                Fc_val = float(Fc_expr.subs(self.T, 300))
                
                # If we get here, it likely matches the Falloff structure
                res = self._package_result(k_0_val, k_inf, subtype='Troe')
                if res:
                    res['params']['troe_params'] = [Fc_val, 1e30, 1e30, 1e30]
                    return res
            except:
                pass
                
        except Exception:
            pass
            
        return None

    def _package_result(self, k_0_expr, k_inf_expr, subtype='Lindemann'):
        arr_det = ArrheniusDetector({'T': self.T, 'M': self.M})
        
        k_0_res = arr_det.detect(k_0_expr)
        if not k_0_res: return None
        
        k_inf_res = arr_det.detect(k_inf_expr)
        if not k_inf_res: return None
        
        return {
            'type': 'falloff',
            'subtype': subtype,
            'params': {
                'low': k_0_res['params'],
                'high': k_inf_res['params']
            }
        }

class ExplicitThirdBodyDetector(RateDetector):
    """
    Detects explicit third-body reactions where M is expanded into specific colliders.
    Example: k = k_N2 * [N2] + k_O2 * [O2]
    """
    def detect(self, expr):
        if not expr.is_Add: return None

        terms = expr.as_ordered_terms()
        if len(terms) < 2: return None

        colliders = {} 
        
        # 1. Analyze each term
        parsed_terms = []
        for term in terms:
            non_T_symbols = [s for s in term.free_symbols if s != self.T]
            parsed_terms.append({ 'term': term, 'symbols': non_T_symbols })

        # 2. Identify Implicit Reactant (Common symbol across all terms)
        if not parsed_terms: return None
        common_symbols = set(parsed_terms[0]['symbols'])
        for pt in parsed_terms[1:]:
            common_symbols &= set(pt['symbols'])
        implicit_reactants = list(common_symbols)
        
        # 3. Identify Collider for each term
        term_data = [] # List of (collider_name, arrhenius_expr, collider_sym)
        
        for pt in parsed_terms:
            syms = pt['symbols']
            potential_colliders = [s for s in syms if s not in common_symbols]
            
            if len(potential_colliders) == 1:
                collider = potential_colliders[0]
                denom = collider
                for ir in implicit_reactants: denom *= ir
                
                arr_part = simplify(pt['term'] / denom)
                term_data.append((collider.name, arr_part, collider))
            elif len(potential_colliders) == 0:
                # Self-collider case
                valid_self_collider = False
                for ir in implicit_reactants:
                    # Check if quadratic in ir
                    if pt['term'].has(ir**2) or (pt['term'].has(ir) and simplify(pt['term']/ir).has(ir)):
                         denom = ir * ir 
                         arr_part = simplify(pt['term'] / denom)
                         term_data.append((ir.name, arr_part, ir))
                         valid_self_collider = True
                         break
                
                if not valid_self_collider: return None
            else:
                return None 

        # 4. Consistency Check & Reference Selection
        if not term_data: return None

        # Prefer N2 as reference
        ref_idx = -1
        for i, (name, _, _) in enumerate(term_data):
            if name == 'N2': ref_idx = i; break
        if ref_idx == -1: ref_idx = 0 
        
        ref_name, ref_expr, ref_sym = term_data[ref_idx]
        
        # Reference must be Arrhenius
        arr_det = ArrheniusDetector({'T': self.T})
        ref_params = arr_det.detect(ref_expr)
        if not ref_params: return None
        
        efficiencies = {}
        for i, (name, expr, sym) in enumerate(term_data):
            ratio = simplify(expr / ref_expr)
            if ratio.is_constant():
                eff = float(ratio)
                if name != ref_name: efficiencies[name] = eff
                else: efficiencies[name] = 1.0 
            else:
                return None 

        implicit_reactant_names = [s.name for s in implicit_reactants]

        return {
            'type': 'three-body',
            'params': ref_params['params'],
            'efficiencies': efficiencies,
            'implicit_reactants': implicit_reactant_names
        }


# ---------------------------------------------------------------------------
# Dispatch chains -- the explicit ordering contract
# ---------------------------------------------------------------------------
# RateEquationSolver binds these class tuples to its symbol environment and
# walks them first-match-wins.  The list order below is authoritative AND
# cross-checked against each class's ``priority`` (tests/
# test_detector_chain_order.py fails if the two disagree), so inserting a
# new detector forces a conscious ordering decision instead of relying on
# list position alone.

#: Run once on the WHOLE expression before term splitting: matches sums of
#: per-collider terms (k*N2 + k*O2 + k*H2O) into one explicit third-body row.
EXPRESSION_PREPASS_DETECTORS = (ExplicitThirdBodyDetector,)

#: Run per additive term (reaction channel), ascending priority.  Photolysis
#: forms first (SUN-dependent), then the M-dependent forms (Falloff before
#: ThreeBody before Arrhenius -- the CLAUDE.md Gotcha #1 guard), closing
#: with the MCMCalculated catch-all.
TERM_DETECTORS = tuple(sorted(
    (
        ZenithAnglePhotolysisDetector,
        SunPowerPhotolysisDetector,
        FalloffDetector,
        ThreeBodyDetector,
        SigmoidBranchingDetector,
        ArrheniusDetector,
        TunnelingArrheniusDetector,
        MCMCalculatedDetector,
    ),
    key=lambda cls: cls.priority,
))