run_name=$1

source /usr/physics/python/anaconda3/etc/profile.d/conda.sh
conda activate vast-pipeline-as331

/import/vera2/ddob1600/AS331/vast-pipeline/manage.py runpipeline $run_name
