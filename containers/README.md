# containers

Container recipes. The software comes from `pixi.lock`, so the container runs the same packages as your laptop.

- `Dockerfile`: Docker image of the Pixi environment. CI builds it and runs the pipeline in it on every push.
- `apptainer.def`: the same image for HPC clusters that use Apptainer.

```bash
docker build --platform linux/amd64 -f containers/Dockerfile -t 9p21-breast-immune:1.0.2 .
docker run --rm -v "$PWD":/work -w /work 9p21-breast-immune:1.0.2 snakemake --cores 4
apptainer build containers/9p21-breast-immune.sif containers/apptainer.def   # Linux, after docker build
```

Data and results are never put in the image; the project folder is mounted at `/work`. Saved images (`*.tar.gz`, `*.sif`) are not committed.
