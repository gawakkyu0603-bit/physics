# SPDX-License-Identifier: Apache-2.0
"""Instrument only the successful summary loop of the PC-90967 certificate."""
import sys
from pathlib import Path
s=Path(sys.argv[1]).read_text()
line="        if(!cells[m]) return 1;"
assert s.count(line)==1
print("// Modified 2026-12-27. Emit a CSV row per passing size on stderr.")
print(s.replace(line,line+'\n        cerr<<m+1<<","<<cells[m]<<","<<trials[m]<<","<<depth[m]<<",PASS\\n";'))
