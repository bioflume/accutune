"""`python -m accutune` is the same as the `accutune` command."""
import sys

from .cli import main

sys.exit(main())
