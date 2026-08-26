from pathlib import Path
import re
import logging

def get_sbid_list(data_dir):
    images = list(data_dir.glob("image.i*.fits"))
    noisemaps = list(data_dir.glob("noiseMap*.fits"))
    meanmaps = list(data_dir.glob("meanMap*.fits"))
    selavy = list(data_dir.glob("selavy*.components.xml"))
    sbid_strs = []

    for filepath in list(images + noisemaps + meanmaps + selavy):
        sbid_str = re.search('.SB[0-9]*.',filepath.name)[0]
        sbid_strs.append(sbid_str[1:-1])

    return sorted(list(set(sbid_strs)))

def get_num_files(base_path, glob_str):
    return len(list(base_path.glob(glob_str)))

def validate_sbid(base_path, sbid_str):
    num_images = get_num_files(base_path, f"image.i*.{sbid_str}.*.fits")
    num_noisemaps = get_num_files(base_path, f"noiseMap.*.{sbid_str}.*.fits")
    num_meanmaps = get_num_files(base_path, f"meanMap.*.{sbid_str}.*.fits")
    num_selavy = get_num_files(base_path, f"selavy*.{sbid_str}.*.components*.xml")
    
    if num_images==1 and num_noisemaps==1 and num_meanmaps==1 and num_selavy==1:
        return True
    elif num_images == num_noisemaps == num_meanmaps == num_selavy:
        logging.warning(f"{num_images} observations per SBID for {sbid_str}")
        return True
    else:
        logging.error("")
        raise Exception(f"Incorrect files for {sbid_str} in {base_path}: {num_images}, {num_noisemaps}, {num_meanmaps}, {num_selavy}")

def generate_config(
    run_name, 
    base_paths,
    overwrite=False,
    ):

    template_path = f'/import/vera2/ddob1600/AS331/pipeline-runs/{run_name}/config_template.yaml'
    config_path = template_path.replace('config_template', 'config')

    if overwrite:
        out_path = config_path
    else:
        out_path = config_path.replace('config', 'config_temp')

    dtypes = ['image', 'selavy', 'noise', 'background']

    input_str = ""

    for dtype in dtypes:
        input_str += f"  {dtype}:\n"
        input_str += f"    glob:\n"
        if dtype == 'image':
            prefix = 'image.i'
            suffix = '.fits'
        elif dtype == 'selavy':
            prefix = 'selavy'
            suffix = 'components*.xml'
        elif dtype == 'noise':
            prefix = 'noiseMap.i'
            suffix = '.fits'
        else:
            prefix = 'meanMap.i'
            suffix = '.fits'
        for base_path in base_paths:
            base_path = Path(base_path)
            sbid_strs = get_sbid_list(base_path)
            for sbid_str in sbid_strs:
                validate_sbid(base_path, sbid_str)
                input_str += f"      - {base_path}/{prefix}*{sbid_str}*{suffix}\n"

    f = open(template_path)
    lines = f.readlines()
    f.close()

    f = open(out_path, 'w')
    for line in lines:
        f.write(line)
        if line == 'inputs:\n':
            f.write(input_str)
    f.close()

def generate_config_old(run_name, include_archival, overwrite=False):
    template_path = f'/import/vera2/ddob1600/AS331/pipeline-runs/{run_name}/config_template.yaml'
    config_path = template_path.replace('config_template', 'config')

    if overwrite:
        out_path = config_path
    else:
        out_path = config_path.replace('config', 'config_temp')

    base_paths = ['/import/vera2/ddob1600/AS331/casda_data/']

    if include_archival:
        base_paths.append('/import/vera2/ddob1600/AS331/AS310_casda_data/')

        for field_dir in Path('/import/vera2/ddob1600/AS331/archival_data/pipeline_data').glob("*"):
            if field_dir.is_file():
                continue
            base_paths.append(str(field_dir))

    dtypes = ['image', 'selavy', 'noise', 'background']

    input_str = ""

    for dtype in dtypes:
        input_str += f"  {dtype}:\n"
        input_str += f"    glob:\n"
        if dtype == 'image':
            prefix = 'image.i'
            suffix = '.fits'
        elif dtype == 'selavy':
            prefix = 'selavy'
            suffix = 'components.xml'
        elif dtype == 'noise':
            prefix = 'noiseMap.i'
            suffix = '.fits'
        else:
            prefix = 'meanMap.i'
            suffix = '.fits'
        for base_path in base_paths:
            base_path = Path(base_path)
            sbid_strs = get_sbid_list(base_path)
            for sbid_str in sbid_strs:
                validate_sbid(base_path, sbid_str)
                input_str += f"      - {base_path}/{prefix}*{sbid_str}*{suffix}\n"

    f = open(template_path)
    lines = f.readlines()
    f.close()

    f = open(out_path, 'w')
    for line in lines:
        f.write(line)
        if line == 'inputs:\n':
            f.write(input_str)
    f.close()

if __name__ == '__main__':
    overwrite = True

    include_archival = False
    run_name = 'casda-as331'
    generate_config(run_name, include_archival, overwrite=overwrite)
    
    include_archival = True
    run_name = 'casda-all'
    generate_config(run_name, include_archival, overwrite=overwrite)
