"""Execute the current-clamp notebook in order."""
import json
from pathlib import Path
from ipykernel.inprocess.manager import InProcessKernelManager

manager = InProcessKernelManager()
manager.start_kernel()
try:
    cells = json.loads(Path('onsets.ipynb').read_text())['cells']
    for cell in cells:
        if cell['cell_type']=='code':
            manager.kernel.shell.run_cell(''.join(cell['source'])).raise_error()
finally:
    manager.shutdown_kernel()
