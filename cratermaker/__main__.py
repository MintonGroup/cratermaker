"""Allow running Cratermaker CLI via `python -m cratermaker <command> ...`."""

from cratermaker.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
