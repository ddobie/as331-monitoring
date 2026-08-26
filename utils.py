from astroquery.casda import Casda
from astropy.coordinates import SkyCoord
import astropy.units as u
import getpass
import tempfile
from pathlib import Path
import time
import re
import pandas as pd
import subprocess
import logging

logger = logging.getLogger()

def get_logger(
    debug: bool = False,
    quiet: bool = False,
    logfile: str = None
) -> logging.RootLogger:
    """
    Set up the logger.

    Args:
        debug: Set stream level to debug.
        quiet: Suppress all non-essential output.
        logfile: File to output log to.

    Returns:
        Logger object.
    """
    logger = logging.getLogger()
    s = logging.StreamHandler()
    if logfile is not None:
        fh = logging.FileHandler(logfile)
        fh.setLevel(logging.DEBUG)
    logformat = '[%(asctime)s] - %(levelname)s - %(message)s'

    formatter = logging.Formatter(logformat, datefmt="%Y-%m-%d %H:%M:%S")

    s.setFormatter(formatter)

    if debug:
        s.setLevel(logging.DEBUG)
    else:
        if quiet:
            s.setLevel(logging.WARNING)
        else:
            s.setLevel(logging.INFO)

    logger.addHandler(s)

    if logfile is not None:
        fh.setFormatter(formatter)
        logger.addHandler(fh)
    logger.setLevel(logging.DEBUG)

    return logger


def get_fields():
    elais_s1 = SkyCoord(9.45, -44.02, unit=u.deg) #ELAIS-S1
    xmm_lss = SkyCoord(35.57, -4.82, unit=u.deg) #XMM_LSS
    ecdfs = SkyCoord(52.98, -28.12, unit=u.deg) #ECDFS
    cosmos = SkyCoord(150.11, 2.23, unit=u.deg) #COSMOS
    edfs_a = SkyCoord(58.9, -49.32, unit=u.deg) #EDFS_a
    edfs_b = SkyCoord(63.6,-47.6, unit=u.deg) #EDFS_b
    
    return [elais_s1, xmm_lss, ecdfs, cosmos, edfs_a, edfs_b]

def build_casda_df(height=6.3, width=7.2):
    logger.debug("Clearing CASDA cache")
    Casda.clear_cache()
    casda_dfs = []
    for sc in get_fields():
        result_table = Casda.query_region(
            sc.to_string('hmsdms'),
            height=f"{height} deg",
            width=f"{width} deg"
        )
        casda_dfs.append(result_table.to_pandas())
    return pd.concat(casda_dfs)

def get_processed_sbids(dest_dir):
    dest_dir = Path(dest_dir)
    file_list = list(dest_dir.glob("*.fits"))
    file_list += list(dest_dir.glob("*.components.xml"))

    sbid_dict = {}
    for file_path in file_list:
        file_name = file_path.name
        sbid = re.findall("SB[^.]*",file_name)[0][2:]
        if sbid not in sbid_dict:
            sbid_dict[sbid] = 1
        else:
            sbid_dict[sbid] += 1
    processed_sbids = []
    for sbid in sbid_dict.keys():
        if sbid_dict[sbid] == 4:
            processed_sbids.append(sbid)

    return processed_sbids


def get_credentials():
    casda_user = input("Username: ")
    casda_password = getpass.getpass()

    return casda_user, casda_password

def download_sbid(sbid, user, password, dest_dir):
    with tempfile.NamedTemporaryFile() as tmp:
        with open(tmp.name, 'w') as f:
            f.write(user+'\n')
            f.write(password+'\n')
        f.close()
        
        subprocess.run(f"./download_sbid_pipeline.sh {sbid} {tmp.name} {dest_dir}", shell=True)

def validate_sbid(sbid, dest_dir):
    dest_dir = Path(dest_dir)
    num_fits = len(list(dest_dir.glob(f"*{sbid}*.fits")))
    num_sel = len(list(dest_dir.glob(f"*{sbid}*.components.xml")))
    
    valid = True
    if num_fits != 3:
        logger.critical(f"Number of FITS files incorrect for SB{sbid} ({num_fits})")
        valid = False
    if num_sel != 1:
        logger.critical(f"Number of selavy catalogues incorrect for SB{sbid} ({num_sel})")
        valid = False
    
    return valid

def process_download(sbid, dest_dir, user, password, max_attempts=10):
    for i in range(max_attempts):
        download_sbid(sbid, user, password, dest_dir)
        if validate_sbid(sbid, dest_dir):
            logger.info(f"SB{sbid} downloaded successfully")
            return
        time.sleep(30)
    logger.critical(f"Unable to download SB{sbid}")

def run_vast_pipeline(run_name):
    subprocess.run(f"./run_vast_pipeline.sh {run_name}", shell=True)
    
def backup_db():
    return
