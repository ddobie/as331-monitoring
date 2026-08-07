sbid=$1
credentials_file=$2
destination_dir=$3

source /usr/physics/python/anaconda3/etc/profile.d/conda.sh
conda activate casdapy-dev

casdapy -v download \
    --sbid $sbid \
    --image-type cont.restored.t0 \
    --image-type cont.noise.t0 \
    --image-type cont.background.t0 \
    --image-pol I \
    --catalogue-type catalogue.continuum.component \
    --catalogue-type catalogue.continuum.island \
    --destination-dir $destination_dir \
    --checksum-fail-mode delete \
    --filenames-like '%taylor.0.restored.conv%' \
    --credentials-file $credentials_file \
    --job-size 10
