"""Use the configured scientific Python, or activate the project's dependencies."""
import os
import sys
from pathlib import Path
serve = str(Path(__file__).with_name("serve.py"))
try:
    import numpy, scipy
except ImportError:
    os.execvp("uv", ["uv", "run", "--with", "numpy", "--with", "scipy", "python", serve, *sys.argv[1:]])
os.execv(sys.executable, [sys.executable, serve, *sys.argv[1:]])
