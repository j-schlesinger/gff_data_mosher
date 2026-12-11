"""Package module entry point for running `python -m gff_data_mosher`."""

from loguru import logger

from gff_data_mosher.cli import main

if __name__ == "__main__":
    logger.info("Entry point execution")
    main()
