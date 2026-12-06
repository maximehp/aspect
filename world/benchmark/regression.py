"""Compatibility entry for the self-cleaning stored-output check."""
import sys
sys.dont_write_bytecode=True
from routine import main
if __name__=='__main__':
    sys.exit(main('check'))
