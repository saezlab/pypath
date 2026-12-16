"""The local mode tests import helpers from each other (``from test_client import ...``).

The client's pytest settings use the importlib import mode, which does not put the
test folder on ``sys.path``, so this does.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
