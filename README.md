## as331-monitoring

Hacky scripts to run real-time monitoring of CASDA for relevant data, download it as it becomes available and then run the VAST pipeline on the resulting observations.


### File description
as331_monitor.py: main monitoring script that runs everything
generate_file_list.py: scripts to generate the lists of files to be ingested into the VAST pipeline and update the config files accordingly
utils.py: Miscellaneous utilities
download_sbid_pipeline.sh: script to download the relevant data for a given SBID. Requires installation of [casdapy](https://github.com/askap-vast/casdapy) inside a conda environment named `casdapy-dev`
run_vast_pipeline.sh: script to run the VAST pipeline for a given run-name. Requires the VAST pipeline to be set up and installed in an environment named `vast-pipeline-as331` and also has the `manage.py` path hardcoded

### Usage instructions
Simply run `python as331_monitor.py`, enter your OPAL credentials (which are not stored anywhere) and the script will do the rest. The run names and corresponding base paths are hardcoded into the main part of the script but can be updated.
