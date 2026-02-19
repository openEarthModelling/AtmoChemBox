from lark import Tree
import re
import hashlib

class KPPInlineExtractor:
    """
    Scans a KPP parse tree for inline rate expressions found in the #EQUATIONS section.
    
    Problem:
    KPP equations often define rates directly inline, e.g.,
    O3 + NO = NO2 + O2 : 1.8e-11 * exp(-180/T);
    
    Solution:
    The RateEquationSolver works with named variables (Symbol -> Expression).
    This extractor identifies these inline expressions, assigns them a unique synthetic name
    (e.g., SYN_a1b2c3d4), and passes this mapping to the solver.
    """
    def __init__(self):
        self.inline_assignments = {} # Maps generated Name -> Rate Expression String
        self.synthetic_map = {}      # Cache: Original Rate String -> Generated Name

    def extract(self, tree: Tree, existing_definitions: set = None):
        """
        Traverses the KPP parse tree to find rate expressions.
        
        :param tree: The Lark parse tree of the KPP file.
        :param existing_definitions: A set of variable names already defined (e.g., from Fortran files).
                                     Used to decide if a rate string is a known variable reference
                                     or a new expression needing a synthetic name.
        :return: A dictionary of new assignments {synthetic_name: expression_string}.
        """
        if existing_definitions is None: existing_definitions = set()
        
        for equation_node in tree.find_data('equation'):
            rate_nodes = list(equation_node.find_data('rate'))
            if not rate_nodes: continue
            
            # The rate expression string (e.g., "ARR(1.0E-12, 2000.0, TEMP)")
            original_rate_str = rate_nodes[0].children[0].value.strip()
            
            # Check if it needs synthetic wrapping
            # Criteria for being "Complex": 
            # 1. Contains math operators (+, -, *, /, parens)
            # 2. OR it is NOT a simple number AND NOT a known variable name
            
            is_defined = original_rate_str.upper() in existing_definitions
            
            is_complex = bool(re.search(r'[+\-*/()]', original_rate_str)) or (
                re.match(r'^[0-9.E+\-]+$', original_rate_str) is None and 
                not is_defined
            )
            
            if is_complex:
                # Use strict original string for hash to ensure consistency
                if original_rate_str in self.synthetic_map:
                    continue # Already processed this identical expression
                
                # Generate a short unique ID based on the content
                expr_hash = hashlib.md5(original_rate_str.encode('utf-8')).hexdigest()[:8]
                syn_name = f"SYN_{expr_hash}"
                
                self.synthetic_map[original_rate_str] = syn_name
                self.inline_assignments[syn_name] = original_rate_str
            else:
                # It's a simple variable reference or constant number.
                # No new assignment needed, just map it to itself.
                self.synthetic_map[original_rate_str] = original_rate_str
                
        return self.inline_assignments