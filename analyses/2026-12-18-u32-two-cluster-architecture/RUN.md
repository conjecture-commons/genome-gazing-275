# Rerun

Seven predictions, one H100, about 10 minutes total.

```sh
export CONJ_SCRATCH=/path/to/scratch   # visible to compute nodes
export CONJ_ACCOUNT=your-slurm-account
pip install -r requirements.txt
sbatch predict.slurm                   # reads *.yaml, writes out/fold/<target>/
python3 check_sites.py                 # coordination geometry from model_0 PDBs
```

`predict.slurm` redirects every cache into scratch. Without that the weight download
fills a typical home quota and the run dies partway through.

MSAs come from the Boltz MSA server, so compute nodes need outbound network access.
Where they do not, generate them separately and pass precomputed `.a3m` files.
