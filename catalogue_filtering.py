from pathlib import Path
#from vasttools.utils import read_selavy
from astropy.io import fits
import numpy as np
from tqdm import tqdm
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.coordinates import Angle
from astropy.io.votable import parse, from_table
from forced_phot import ForcedPhot

import numpy as np
import pandas as pd
from astropy.table import Table

from utils import get_fields

import argparse

ddf_sc = SkyCoord(get_fields())

def read_selavy(
    selavy_path: str,
    cols = None
) -> pd.DataFrame:
    """
    Load a selavy catalogue from file. Can handle VOTables and csv files.

    Args:
        selavy_path: Path to the file.
        cols: Columns to use. Defaults to None, which returns all columns.

    Returns:
        Dataframe containing the catalogue.
    """

    if selavy_path.endswith(".xml") or selavy_path.endswith(".vot"):
        df = Table.read(
            selavy_path, format="votable", use_names_over_ids=True
        ).to_pandas()
        if cols is not None:
            df = df[df.columns.intersection(cols)]
    elif selavy_path.endswith(".csv"):
        # CSVs from CASDA have all lowercase column names
        df = pd.read_csv(selavy_path, usecols=cols).rename(
            columns={"spectral_index_from_tt": "spectral_index_from_TT"}
        )
    else:
        df = pd.read_fwf(selavy_path, skiprows=[1], usecols=cols)

    # Force all flux values to be positive
    for colname in ['flux_peak', 'flux_peak_err', 'flux_int', 'flux_int_err']:
        if colname in df.columns:
            df[colname] = df[colname].abs()
    return df

def max_angular_sep_per_island(df, ra_col='ra_deg_cont', dec_col='dec_deg_cont', island_col='island_id'):
    """
    df: DataFrame with columns [island_col, ra_col, dec_col] (degrees)
    returns: DataFrame with columns [island_col, 'max_sep_deg', 'n_sources']
    """
    ra = np.radians(df[ra_col].to_numpy())
    dec = np.radians(df[dec_col].to_numpy())

    # unit vectors (x, y, z)
    x = np.cos(dec) * np.cos(ra)
    y = np.cos(dec) * np.sin(ra)
    z = np.sin(dec)
    V = np.column_stack([x, y, z])

    # sort by island so each group is a contiguous slice — avoids groupby overhead
    order = np.argsort(df[island_col].to_numpy(), kind='stable')
    island_sorted = df[island_col].to_numpy()[order]
    V_sorted = V[order]

    # boundaries of each island's slice
    uniq_islands, start_idx, counts = np.unique(
        island_sorted, return_index=True, return_counts=True
    )

    max_sep = np.zeros(len(uniq_islands))
    min_sep = np.zeros(len(uniq_islands))

    for i, (s, n) in tqdm(enumerate(zip(start_idx, counts))):
        if n == 1:
            max_sep[i] = 0.0
            continue
        Vi = V_sorted[s:s+n]              # n x 3
        gram = Vi @ Vi.T                  # n x n dot products
        min_dot = np.clip(gram.min(), -1.0, 1.0)
        max_sep[i] = np.degrees(np.arccos(min_dot))

        np.fill_diagonal(gram, -np.inf)
        max_dot = np.clip(gram.max(), -1.0, 1.0)
        min_sep[i] = np.degrees(np.arccos(max_dot))

    return pd.DataFrame({
        island_col: uniq_islands,
        'max_sep_deg': max_sep,
        'min_sep_deg': min_sep,
        'n_sources': counts
    })


def process_observation(component_path, out_dir):
    # Set up all the relevant paths
    component_path = str(component_path)
    island_path = component_path.replace('.components.xml', '.islands.xml')
    image_path = component_path.replace('selavy-image', 'image').replace('.components.xml', '.fits')
    noisemap_path = image_path.replace('image.', 'noiseMap.image.')
    meanmap_path = image_path.replace('image.', 'meanMap.image.')
    
    # Open all the relevant data
    component_df = read_selavy(component_path)
    island_df = read_selavy(island_path)
    islands_sc = SkyCoord(island_df.ra_deg_cont, island_df.dec_deg_cont, unit=u.deg)
    
    with fits.open(image_path) as hdul:
        image_header = hdul[0].header
    bmaj = image_header['BMAJ']*3600
    bmin = image_header['BMIN']*3600
    bpa = image_header['BPA']
    
    
    # Pull out the islands that need to be edited
    islands_to_edit = get_islands_to_edit(component_df, island_df, bmaj, bmin, bpa)
    islands_to_edit_mask = island_df.island_id.isin(islands_to_edit).values
    
    print(f"Will calculate forced fits for {len(islands_to_edit)} of {len(island_df)}")
    
    # Calculate the updated component values
    forced_df = calc_forced_fits(
        islands_sc[islands_to_edit_mask],
        image_path,
        noisemap_path,
        meanmap_path
    )
    forced_df['island_id'] = islands_to_edit
    forced_df = forced_df.set_index('island_id')
    
    update_component_cat(component_path, islands_to_edit, forced_df, out_dir)

def get_islands_to_edit(component_df, island_df, bmaj, bmin, bpa):
    # Do some initial calculations and setup
    island_df['compactness'] = island_df.flux_int/island_df.flux_peak
    component_df['compactness'] = component_df.flux_int/component_df.flux_peak
    component_df['flag_c4'] = component_df.flag_c4.astype(bool)
    
    # Implement Stefan's metric
    island_df['stef_metric'] = (island_df.maj_axis*island_df.min_axis)/(bmaj*bmin)
    multiple_component_islands = island_df.query('n_components > 1')
    stef_metric_med_multiple = np.median(multiple_component_islands['stef_metric'])
    
    # Implement my multi-component filtering
    sibling_measurements_df = component_df[component_df.island_id.isin(multiple_component_islands.island_id)]
    island_seps_df = max_angular_sep_per_island(sibling_measurements_df)
    island_seps_df['max_sep_ratio'] = island_seps_df.max_sep_deg*3600/bmaj
    island_seps_df['min_sep_ratio'] = island_seps_df.min_sep_deg*3600/bmaj
    
    sibling_island_df = pd.merge(multiple_component_islands, island_seps_df[['island_id', 'max_sep_ratio', 'min_sep_ratio']], on='island_id')
    
    
    islands_to_edit = sibling_island_df.query(f'stef_metric < {stef_metric_med_multiple} | max_sep_ratio < 1.0').island_id.values
    
    return islands_to_edit

def calc_forced_fits(
    islands_sc,
    image_path,
    noise_path,
    mean_path,
    max_offset = 15*u.arcsec,
    max_maj_offset= 5*u.arcsec,
    max_min_offset=5*u.arcsec,
    max_pa_offset=180*u.deg
    ):
    
    FP = ForcedPhot(image_path, mean_path, noise_path, use_numba=False)
    results = FP.measure(
        islands_sc,
        max_offset=max_offset,
        max_maj_offset=max_maj_offset,
        max_min_offset=max_min_offset,
        max_pa_offset=max_pa_offset,
        use_clusters=False,
    )
    
    #flux_peak, flux_peak_err, flux_int, flux_int_err, chisq, dof, iscluster, fit_a, fit_a_err, fit_b, fit_b_err, fit_pa, fit_pa_err, sc, ra_err_arcsec, dec_err_arcsec = results
    
    df = pd.DataFrame({
        'flux_peak':results[0]*1e3,
        'flux_int':results[2]*1e3,
        'flux_peak_err':results[1]*1e3,
        'flux_int_err':results[3]*1e3,
        'maj_axis': results[7],
        'maj_axis_err': results[8],
        'min_axis': results[9],
        'min_axis_err': results[10],
        'pos_ang': results[11],
        'pos_ang_err': results[12],
        'ra_hms_cont':results[13].ra.to_string(unit=u.hourangle, sep=':'),
        'dec_dms_cont':results[13].dec.to_string(unit=u.deg, sep=':'),
        'ra_err': results[14],
        'dec_err': results[15]
    })
    return df

def crop_catalogue(table, field_centres, height=6.3*u.deg, width=7.3*u.deg):
    cat_sc = SkyCoord(table['ra_deg_cont'], table['dec_deg_cont'], unit=u.deg)

    offset_frames = field_centres.skyoffset_frame()
    cat_offset = cat_sc[:, None].transform_to(offset_frames[None, :])

    dlon = cat_offset.lon.wrap_at(180 * u.deg)
    dlat = cat_offset.lat
    
    in_box = (np.abs(dlon) <= width/2) & (np.abs(dlat) <= height/2)
    in_box = in_box.any(axis=1)
    
    """
    print(np.median(np.abs(dlon), axis=0), np.median(np.abs(dlat), axis=0))
    
    print(np.max(np.abs(dlon), axis=0), np.max(np.abs(dlat), axis=0))
    
    print(np.min(np.abs(dlon), axis=0), np.min(np.abs(dlat), axis=0))
    
    print(len(table))
    print(in_box.sum())
    print(in_box.shape)
    """
    return table[in_box]

    

def update_component_cat(component_path, islands_to_edit, forced_df, out_dir):
    out_path = component_path.replace('.xml', '.filtered.xml')
    out_path = str(out_dir / Path(out_path).name)
    print(out_path)
    vot = parse(component_path)
    table = vot.get_first_table().to_table(use_names_over_ids=True)
    table_clean = table[~np.array(table["flag_c4"]).astype(bool)]
    
    edit_mask = np.isin(np.array(table_clean["island_id"]).astype(str), islands_to_edit)
    is_a_component = np.char.endswith(
        np.array(table_clean["component_id"]).astype(str), "a"
    )
    drop_mask = edit_mask & ~is_a_component
    table_clean = table_clean[~drop_mask]
    
    edit_idx = np.where(np.isin(table_clean["island_id"], islands_to_edit))
    islands_to_edit_ordered = table_clean["island_id"][edit_idx]
    
    for col in forced_df.columns:
        new_vals = forced_df.loc[islands_to_edit_ordered, col].values
        table_clean[col][edit_idx] = new_vals
    table_clean['has_siblings'][edit_idx] = 0
    table_out = crop_catalogue(table_clean, ddf_sc) 
    from_table(table_out).to_xml(out_path)


def main(data_path, out_dir, overwrite=False):
    to_process = list(data_path.glob("*.components.xml"))
    already_processed = list(out_dir.glob("*.components.filtered.xml"))
    print(f"{len(to_process)} to process ({len(already_processed)} already run)")
    for component_path in tqdm(to_process):
        out_path = out_dir / Path(component_path).name.replace('.xml', '.filtered.xml')
        if out_path.is_file() and not overwrite:
            continue
        process_observation(str(component_path), out_dir)

def make_symlinks(in_dir, out_dir):
    for fits_file in tqdm(list(in_dir.glob("*.fits"))):
        filtered_file = out_dir / fits_file.name.replace(".fits", ".filtered.fits")
        if filtered_file.exists():
            continue
        filtered_file.symlink_to(fits_file)


def run_all(overwrite=True):
    print("Running AS331 data...")
    in_dir = Path('/import/vera2/ddob1600/AS331/casda_data')
    out_dir = Path('/import/vera2/ddob1600/AS331/casda_data_filtered')
    main(in_dir, out_dir, overwrite=overwrite)
    make_symlinks(in_dir, out_dir)
    
    print("Running deep archival data...")
    in_dir = Path('/import/vera2/ddob1600/AS331/archival_data/deep_archival_data')
    out_dir = Path('/import/vera2/ddob1600/AS331/archival_data_filtered/deep_archival_data')
    main(in_dir, out_dir, overwrite=overwrite)
    make_symlinks(in_dir, out_dir)

    print("Running other archival data...")
    in_dir = Path('/import/vera2/ddob1600/AS331/archival_data/other_archival_data')
    out_dir = Path('/import/vera2/ddob1600/AS331/archival_data_filtered/other_archival_data')
    main(in_dir, out_dir, overwrite=overwrite)
    make_symlinks(in_dir, out_dir)

    print("Running VAST archival data...")
    in_dir = Path('/import/vera2/ddob1600/AS331/archival_data/vast_archival_data')
    out_dir = Path('/import/vera2/ddob1600/AS331/archival_data_filtered/vast_archival_data')
    main(in_dir, out_dir, overwrite=overwrite)
    make_symlinks(in_dir, out_dir)

    print("Running RACS data...")
    in_dir = Path('/import/vera2/ddob1600/AS331/archival_data/racs_archival_data')
    out_dir = Path('/import/vera2/ddob1600/AS331/archival_data_filtered/racs_archival_data')
    main(in_dir, out_dir, overwrite=overwrite)
    make_symlinks(in_dir, out_dir)



def cli():
    """CLI entry point for running process_observation on a single component catalogue."""
    parser = argparse.ArgumentParser(
        description="Recompute forced fits for problematic multi-component islands "
                     "in a selavy component catalogue."
    )
    parser.add_argument(
        "component_path",
        type=Path,
        help="Path to the *.components.xml selavy catalogue file.",
    )
    parser.add_argument(
        "out_dir",
        type=Path,
        help="Directory to write the filtered output catalogue to.",
    )

    args = parser.parse_args()
    process_observation(args.component_path, args.out_dir)
    make_symlinks(args.component_path.parent, args.out_dir)


if __name__ == '__main__':
    cli()
    #run_all()
