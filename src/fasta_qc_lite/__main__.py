"""Allow ``python -m fasta_qc_lite``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
