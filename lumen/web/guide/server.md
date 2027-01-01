# Run Lumen on a shared server or cluster

Two containers hold the app with all its examples and the Python package. Use them where nothing may be installed, where the internet is closed, or for many sections at once.

**Research use only. Not for clinical use.** The container has no login of its own. Put it behind the access control of your institution before you open it to others.

## The app on your own server

Get the [source](https://github.com/lumen-omics/lumen-omics.github.io), then run this in its folder:

```
docker build -t lumen .
docker run --rm -p 127.0.0.1:8080:8080 lumen
```

Lumen is now at http://localhost:8080 on that computer. The server only sends the app. Each person's files are read and analyzed in their own browser, as on the public website. See [where your data stay](privacy.md).

For a server that others can open, put a web server with HTTPS in front of it. Browsers allow WebGPU and work without a network only over HTTPS or on localhost.

## A whole analysis without a screen

```
docker run --rm --user $(id -u):$(id -g) -v "$PWD":/data lumen run section.h5ad results
```

The file needs raw counts and the coordinates in `obsm["spatial"]`. The command checks quality, finds clusters, computes a layout and marker genes, and then tests spatial genes and neighborhoods.

| File in `results` | What it holds |
|---|---|
| result.h5ad | Everything, for Scanpy, Squidpy or Lumen in Python |
| result.lum | The same section for the app: choose it with “Open your data” |
| markers.csv, spatial_genes.csv, neighborhoods.csv | The result tables |
| run.json | The version, settings, and number of cells before and after quality control |

`--resolution`, `--neighbors`, `--layer` and `--seed` change the analysis. `lumen run --help` lists them.

## On a cluster

Most clusters have Apptainer instead of Docker:

```
apptainer build lumen.sif apptainer.def
apptainer run lumen.sif run section.h5ad results
```

[lumen.slurm](https://github.com/lumen-omics/lumen-omics.github.io/blob/main/cluster/lumen.slurm) runs one job for each file in a folder. Change its memory and time to fit your data and your cluster.

## Without a container

After `pip install .`, the same two commands are `lumen serve` and `lumen run section.h5ad results`. This way the example datasets open only from the source folder.
