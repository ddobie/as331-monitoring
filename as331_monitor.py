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

import os
from pathlib import Path
import re
import subprocess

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

as331_paths = [
    '/import/vera2/ddob1600/AS331/casda_data/'
]

deep_archival_paths = [
    '/import/vera2/ddob1600/AS331/archival_data/deep_archival_data/'
]

shallow_archival_paths = [
    '/import/vera2/ddob1600/AS331/archival_data/racs_archival_data/',
    '/import/vera2/ddob1600/AS331/archival_data/vast_archival_data/',
    '/import/vera2/ddob1600/AS331/archival_data/other_archival_data/'
]

as331_paths_filtered = [
    '/import/vera2/ddob1600/AS331/casda_data_filtered/'
]

deep_archival_paths_filtered = [
    '/import/vera2/ddob1600/AS331/archival_data_filtered/deep_archival_data/'
]

shallow_archival_paths_filtered = [
    '/import/vera2/ddob1600/AS331/archival_data_filtered/racs_archival_data/',
    '/import/vera2/ddob1600/AS331/archival_data_filtered/vast_archival_data/',
    '/import/vera2/ddob1600/AS331/archival_data_filtered/other_archival_data/'
]

ignored_vast_fields = [
    # COSMOS
    'VAST_1033+06',
    'VAST_1033+00',
    # EDFS
    'VAST_0310-56', 
    'VAST_0352-56',
    'VAST_0435-56',
    'VAST_0455-50',
    # XMM_LSS
    'VAST_0151+00',
    'VAST_0151-06',
    'VAST_0251+00',
    'VAST_0251-04',
]

ignored_racs_fields = [
    #COSMOS
    'RACS_0940+09',
    'RACS_1001+09',
    'RACS_1023+09',
    'RACS_0940-04',
    'RACS_1001-04',
    'RACS_1023-04',
    #ECDFS
    'RACS_0404-25',
    #EDFS
    'RACS_0355-41',
    'RACS_0423-41',
    'RACS_0450-41',
    'RACS_0444-46',
    'RACS_0455-50',
    'RACS_0352-56',
    'RACS_0435-56',
    'RACS_0429-55',
    'RACS_0317-55',
    'RACS_0354-55',
    #ELAIS-S1
    'RACS_0000-37',
    'RACS_0026-37',
    'RACS_0052-37',
    'RACS_0030-37',
    'RACS_0101-37',
    'RACS_0016-51',
    'RACS_0049-51',
    #XMM_LSS
    'RACS_0151+00',
    'RACS_0125+00',
    'RACS_0151-06',
    'RACS_0251+00',
    'RACS_0251-04',
    'RACS_0251-09',
]

def main(
    run_names,
    base_paths_per_run,
    as331_dest_dir = "/import/vera2/ddob1600/AS331/casda_data/",
    sleep_time = 1800,
    run_pipeline=True,
    ):
    user, password = get_credentials()
    
    while True:
        logger.info("Checking for new SBIDs...")
        
        try:
            casda_df = build_casda_df()
        except Exception as e:
            logger.critical("Encountered exception while building CASDA df")
            logger.critical(e)
            time.sleep(sleep_time)

        new_sbids = run_check(casda_df, as331_dest_dir)
        new_archival_sbids = run_archival_check(casda_df)
        num_new = len(new_sbids) + len(new_archival_sbids)
        if num_new == 0:
            logger.info(f"No new SBIDs. Sleeping for {sleep_time}s")
            time.sleep(sleep_time)
        else:
            logger.info(f"Found {num_new} new SBIDs.")
            logger.info(new_sbids)
            logger.info(new_archival_sbids)
            for sbid in new_sbids:
                logger.info(f"Processing SB{sbid}...")
                process_download(
                    sbid,
                    as331_dest_dir,
                    user,
                    password
                )
                as331_dest_dir = Path(as331_dest_dir)
                filtered_dest_dir = as331_dest_dir.parent / (as331_dest_dir.name + '_filtered')
                run_catalogue_filtering(sbid, as331_dest_dir, filtered_dest_dir)

            for sbid, archive_dir in new_archival_sbids:
                logger.info(f"Processing SB{sbid}...")
                process_download(
                    sbid,
                    archive_dir,
                    user,
                    password
                )
                archive_dir = Path(archive_dir)
                filtered_dest_dir = archive_dir.parent.parent / (archive_dir.parent.name + "_filtered") / archive_dir.name
                run_catalogue_filtering(sbid, archive_dir, filtered_dest_dir)
            if run_pipeline:
                process_runs(run_names, base_paths_per_run)

def run_catalogue_filtering(sbid, in_dir, out_dir):
    in_file = list(in_dir.glob(f"selavy-*{sbid}*.components.xml"))[0]
    subprocess.run(
        f"./run_catalogue_filtering.sh {in_file} {out_dir}", shell=True
    )

def process_runs(
    run_names,
    base_paths_per_run,
    backup_script_path = '/import/vera2/ddob1600/AS331/pipeline-db-backup/dump_db_backup.sh',
    dump_db = True,
    run_pipeline=True,
    ):
    
    if dump_db:
        backup_script_dir = Path(backup_script_path).parent
        os.system(f"cd {backup_script_dir}; bash {backup_script_path}")
    
    for run_name, base_paths in zip(run_names, base_paths_per_run):
        logger.info(f"{run_name} - Generating updated pipeline configuration...")
        generate_config(run_name, base_paths, overwrite=True)

        if run_pipeline:
            logger.info(f"{run_name} - Running VAST pipeline...")
            run_vast_pipeline(run_name)

def run_check(casda_df, dest_dir):
    as331_query = "obs_collection == 'Radio monitoring of the Rubin Deep Drilling Fields'"
    as331_sbids = casda_df.query(as331_query)
    as331_sbids = as331_sbids.drop_duplicates('obs_id').obs_id.str.replace('ASKAP-','').values
    
    as331_sbids_processed = np.asarray(get_processed_sbids(dest_dir))
    logger.debug("AS331 SBIDS:")
    logger.debug(sorted(as331_sbids))
    logger.debug(sorted(as331_sbids_processed))
    new_as331_sbids = as331_sbids[~np.isin(as331_sbids, as331_sbids_processed)]
    logger.debug(sorted(new_as331_sbids))
    
    return new_as331_sbids

def run_archival_check(
    casda_df,
    deep_dir = '/import/vera2/ddob1600/AS331/archival_data/deep_archival_data/',
    vast_dir = '/import/vera2/ddob1600/AS331/archival_data/vast_archival_data/',
    racs_dir = '/import/vera2/ddob1600/AS331/archival_data/racs_archival_data/',
    other_dir = '/import/vera2/ddob1600/AS331/archival_data/other_archival_data/',
    ):
    
    askap_df = casda_df[casda_df.obs_id.str.startswith('ASKAP')]
    askap_df = askap_df[askap_df.obs_collection.isin(good_collections).values]
    askap_df = askap_df[askap_df.filename.str.startswith('meanMap')]
    askap_df['sbid'] = askap_df.obs_id.str.replace('ASKAP-','').astype(int)
    askap_df = askap_df.drop_duplicates(['obs_id', 's_ra', 's_dec']).sort_values('sbid')
    askap_df = askap_df[askap_df.quality_level.isin(['GOOD', 'UNCERTAIN'])]
    askap_sbids = askap_df.sbid
    
    racs_mask = askap_df.obs_collection.str.contains('Rapid ASKAP')
    vast_mask = askap_df.obs_collection.str.contains('VAST')
    other_mask = askap_df.obs_collection.str.contains('Other')
    deep_mask = (~vast_mask) & (~racs_mask) & (~other_mask)
    
    ignored_vast_fields_pattern = '|'.join(map(re.escape, ignored_vast_fields))
    ignored_vast_fields_mask = askap_df.filename.str.contains(ignored_vast_fields_pattern)
    vast_mask = vast_mask & ~ignored_vast_fields_mask
    
    ignored_racs_fields_pattern = '|'.join(map(re.escape, ignored_racs_fields))
    ignored_racs_fields_mask = askap_df.filename.str.contains(ignored_racs_fields_pattern)
    racs_mask = racs_mask & ~ignored_racs_fields_mask
    
    dir_list = [deep_dir, vast_dir, racs_dir, other_dir]
    mask_list = [deep_mask, vast_mask, racs_mask, other_mask]
    
    #dir_list = [deep_dir, other_dir]
    #mask_list = [deep_mask, other_mask]
    
    sbids_info = []
    for data_dir, mask in zip(dir_list, mask_list):
        sbids = askap_sbids[mask].values
        sbids_processed = np.asarray(get_processed_sbids(data_dir)).astype(int)
        new_sbids = sbids[~np.isin(sbids, sbids_processed)]
        logger.debug(data_dir)
        logger.debug(sorted(sbids))
        logger.debug(sorted(sbids_processed))
        logger.debug(sorted(new_sbids))
        logger.debug("\n\n\n")
        for sbid in new_sbids:
            sbids_info.append((sbid, data_dir))

    return sbids_info

def run_filtering():
    from catalogue_filtering import process_observation

if __name__ == '__main__':
    
    #run_names = ['casda-as331', 'casda-complete', 'casda-deep']
    #base_paths = [
    #    as331_paths,
    #    as331_paths+deep_archival_paths+shallow_archival_paths,        
    #    as331_paths+deep_archival_paths,
    #]
    
    #main(run_names, base_paths, run_pipeline=False)
    #exit()
    
    run_names = [
        'casda-as331-filtered',
        'casda-complete-filtered',
        #'casda-deep-filtered'
    ]
    base_paths = [
        as331_paths_filtered,
     as331_paths_filtered + deep_archival_paths_filtered + shallow_archival_paths_filtered,        
        #as331_paths_filtered + deep_archival_paths_filtered,
    ]

    main(run_names, base_paths, run_pipeline=True)
    
    #process_runs(run_names[1:2], base_paths[1:2], run_pipeline=True, dump_db=False)
    
    
    
    
    #main(run_names, base_paths)
    #process_runs(run_names, base_paths, dump_db=False, run_pipeline=True)
