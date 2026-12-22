#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Make a single free-form file for Abaqus without include paths
"""Run with either site Python or Abaqus Python (2.7 or 3.x)."""
from __future__ import print_function
import io
import os
import re
import sys

src = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src')
if len(sys.argv) != 2:
    sys.exit('Usage: python tools/bundle.py OUTPUT.for')
if os.path.exists(sys.argv[1]):
    sys.exit('Refusing to overwrite an existing file: ' + sys.argv[1])
parts = []
with io.open(os.path.join(src, 'user.for'), encoding='utf-8') as stream:
    for line in stream:
        match = re.match(r"^include '([a-z0-9_]+\.f90)'", line)
        if match:
            with io.open(os.path.join(src, match.group(1)), encoding='utf-8') as unit:
                parts.append(unit.read() + u'\n')
        else:
            parts.append(line)
with io.open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as output:
    output.writelines(parts)
print('Wrote ' + sys.argv[1])
