#!/usr/bin/env python3
"""Print the LRAA version this study runs on (common.py: LRAA_VER, the bulk GTF label, the code checkout's tag)."""
import subprocess
from common import *
code = subprocess.run(["git", "-C", LRAA_HOME, "describe", "--tags", "--always"], capture_output=True, text=True, check=True).stdout.strip()
print(f"LRAA_VER\t{LRAA_VER}\nBULK_TOOL\t{TOOL}\nLRAA_CODE\t{code}")
