"""Rebuild all aggregate outputs and run alternative checks."""
from pathlib import Path
import subprocess,sys
for module in ['transition','alternatives','curvature','adverse','limits','verify']:
 subprocess.run([sys.executable,'-B',str(Path(__file__).with_name(module+'.py'))],check=True)
