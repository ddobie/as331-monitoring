from astroquery.casda import Casda
from astropy.coordinates import SkyCoord
import astropy.units as u
import pandas as pd
import numpy as np
from logging import getLogger
import time

from utils import (
    build_casda_df, process_download, run_vast_pipeline,
    get_credentials, get_processed_sbids, get_logger
)
from generate_file_list import generate_config

logger = get_logger(debug=True)

good_collections = [
    'The Rapid ASKAP Continuum Survey',
    'ASKAP Pilot Survey for VAST',
    'ASKAP Pilot Survey for EMU',
    'ASKAP Pilot Survey for POSSUM',
    'ASKAP Pilot Survey for FLASH',
    'WALLABY',
    'ASKAP Early Science Widefield HI Survey',
    'VAST',
    'EMU',
    'POSSUM',
    'FLASH',
    'A Radio Reference for the Rubin Deep Drilling Fields',
    'Other ASKAP pilot science including tests, TOOs or guest observations',
]


def run_archival_check(
    deep_dir = '/import/vera2/ddob1600/AS331/archival_data/deep_archival_data/',
    vast_dir = '/import/vera2/ddob1600/AS331/archival_data/vast_archival_data/',
    racs_dir = '/import/vera2/ddob1600/AS331/archival_data/racs_archival_data/',
    other_dir = '/import/vera2/ddob1600/AS331/archival_data/other_archival_data/',
    ):
    
    try:
        #casda_df = build_casda_df()
        #casda_df.to_parquet('test_casda_df.parquet')
        casda_df = pd.read_parquet('test_casda_df.parquet')
    except Exception as e:
        logger.critical("Encountered exception while building CASDA df")
        logger.critical(e)
        return []
    
    askap_df = casda_df[casda_df.obs_id.str.startswith('ASKAP')]
    askap_df = askap_df[askap_df.obs_collection.isin(good_collections).values]
    askap_df = askap_df[askap_df.filename.str.startswith('meanMap')]
    askap_df['sbid'] = askap_df.obs_id.str.replace('ASKAP-','').astype(int)
    askap_df = askap_df.drop_duplicates(['obs_id', 's_ra', 's_dec']).sort_values('sbid')
    askap_df = askap_df[askap_df.quality_level.isin(['GOOD', 'UNCERTAIN'])]
    askap_sbids = askap_df.sbid
    
    vast_mask = askap_df.obs_collection.str.contains('VAST')
    racs_mask = askap_df.obs_collection.str.contains('Rapid ASKAP')
    other_mask = askap_df.obs_collection.str.contains('Other')
    deep_mask = (~vast_mask) & (~racs_mask) & (~other_mask)
    
    dir_list = [deep_dir, vast_dir, racs_dir, other_dir]
    mask_list = [deep_mask, vast_mask, racs_mask, other_mask]
    
    sbids_info = []
    for data_dir, mask in zip(dir_list, mask_list):
        sbids = askap_sbids[mask].values
        sbids_processed = np.asarray(get_processed_sbids(data_dir))
        new_sbids = sbids[~np.isin(sbids, sbids_processed)]
        for sbid in new_sbids:
            sbids_info.append((sbid, data_dir))

    return sbids_info
    

if __name__ == '__main__':
    run_archival_check()
