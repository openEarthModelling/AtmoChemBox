import re
import logging

logger = logging.getLogger(__name__)

class FortranReader:
    """
    Reads a Fortran 90 file and extracts:
    1. Parameter constants (INTEGER, PARAMETER :: NAME = VAL)
    2. Variable assignments (NAME = EXPR or NAME(IDX) = EXPR)
    
    Does NOT perform mathematical parsing, only string extraction and cleanup.
    """
    def __init__(self, f90_path):
        self.f90_path = f90_path
        self.constants = {}    # name -> int
        self.assignments = {}  # name -> str (expression)
        self.ordered_vars = [] # list of names in order of appearance

    def read(self):
        if not self.f90_path: return
        
        try:
            with open(self.f90_path, 'r') as f:
                content = f.read()
        except FileNotFoundError:
            logger.warning(f"Fortran file not found: {self.f90_path}")
            return

        # 1. Global Cleanup
        # Remove comments
        content = re.sub(r'!.*$', '', content, flags=re.MULTILINE)
        # Handle line continuation (& at end of line or start of next)
        content = re.sub(r'&\s*\n\s*&?', ' ', content)
        
        lines = content.split('\n')
        
        # Regex for assignments: VAR = EXPR or VAR(IDX) = EXPR
        assign_pattern = re.compile(r'^\s*([A-Z0-9_]+)(?:\((.+?)\))?\s*=\s*(.+)$', re.IGNORECASE)
        # Regex for PARAMETER
        param_pattern = re.compile(r'^\s*INTEGER\s*,\s*PARAMETER\s*::\s*(.+)$', re.IGNORECASE)

        in_subroutine = False
        
        for line in lines:
            line = line.strip()
            if not line: continue
            
            if 'SUBROUTINE' in line.upper(): in_subroutine = True
            if 'END SUBROUTINE' in line.upper(): in_subroutine = False
            
            # Process Parameters (Global or Local)
            if 'PARAMETER' in line.upper():
                match = param_pattern.match(line)
                if match:
                    decls = match.group(1).split(',')
                    for decl in decls:
                        if '=' in decl:
                            k, v = decl.split('=')
                            try:
                                self.constants[k.strip().upper()] = int(v.strip())
                            except ValueError: pass
                continue

            if in_subroutine:
                match = assign_pattern.match(line)
                if match:
                    var_name = match.group(1).strip().upper() # Force Upper
                    idx_str = match.group(2)
                    expr_str = match.group(3).strip()
                    
                    final_name = var_name
                    
                    if idx_str:
                        # Handle Array: J(1) -> J_1 or J(J_NOA) -> J_1
                        resolved_idx = self._resolve_index(idx_str)
                        if resolved_idx is not None:
                            final_name = f"{var_name}_{resolved_idx}"
                        else:
                            # Fallback: maintain symbolic index if possible or warn?
                            # For now, append raw string (cleaned)
                            clean_idx = idx_str.strip().upper()
                            final_name = f"{var_name}_{clean_idx}"
                    
                    if final_name not in self.assignments:
                        self.assignments[final_name] = expr_str
                        self.ordered_vars.append(final_name)
                        # print(f"DEBUG: FortranReader found assignment: {final_name} = {expr_str}")

    def _resolve_index(self, idx_str):
        idx_str = idx_str.strip().upper()
        if idx_str.isdigit():
            return int(idx_str)
        if idx_str in self.constants:
            return self.constants[idx_str]
        return None
