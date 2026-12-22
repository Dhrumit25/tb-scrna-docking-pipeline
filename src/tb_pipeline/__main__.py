"""Allow running the CLI with ``python -m tb_pipeline``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
