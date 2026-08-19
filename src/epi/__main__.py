"""Allow ``python -m epi`` as well as the installed ``epi`` command."""

from epi.cli import main

raise SystemExit(main())
