import logging
import os

# This is the function behind `TEsmall --install-db`. It is called directly because
# that option was added after the 2.1.0 release.
from TEsmall.settings import get_requirements

# Send all output to the log file, including that of wget (started by TEsmall)
with open(snakemake.log[0], "w") as log:
    os.dup2(log.fileno(), 1)
    os.dup2(log.fileno(), 2)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

# Does nothing if the database is already complete
get_requirements(snakemake.params["dbfolder"], snakemake.params["genome"])
logging.info("TEsmall genome database installed")
