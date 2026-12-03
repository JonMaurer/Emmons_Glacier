from pathlib import Path
import shutil
import subprocess
import pooch
import remotezip


def zip_member_downloader(member):
    r"""A pooch downloader that fetches one member of a remote zip file using
    HTTP remote range requests"""
    def download(url, output_file, pooch_instance, check_only=False):
        with remotezip.RemoteZip(url) as archive, archive.open(member) as src:
            with open(output_file, "wb") as dest:
                shutil.copyfileobj(src, dest)

    return download


def reproject(epsg):
    def processor(fname, action, instance):
        input_path = Path(fname)
        output_path = input_path.with_stem(f"{input_path.stem}-{epsg}")
        if action in ("download", "update") or not output_path.exists():
            command = (
                f"rio warp --dst-crs EPSG:{epsg} --output {output_path} {fname}"
            )
            subprocess.run(command.split(), check=True)
        return str(output_path)
    return processor


# Fetch the bed DEM from the Zenodo archive.
bed_data_doi = "10.5281/zenodo.24764862"
pooch.retrieve(
    fname="basalsurf.tif",
    url=f"doi:{bed_data_doi}/basalsurf.tif",
    known_hash="md5:5af84350f22f8b9f05bc42c952b9ca02",
    processor=reproject(epsg=32610),
    progressbar=True,
    path="./data",
)

# Fetch the Farinotti & Huss ice thickness estimates. We only want the results
# from model 2; the ensemble average is trash.
eth_url = "https://www.research-collection.ethz.ch"
emmons_rgi = 14297
ident = "ef49b5e9-06bd-47cc-b63d-e04d94852549"
thickness_file = f"thickness_RGI60-02.{emmons_rgi}.tif"
pooch.retrieve(
    fname=thickness_file,
    url=f"{eth_url}/server/api/core/bitstreams/{ident}/content",
    known_hash="md5:0a0601a216602cf4ba5de3395faa02b8",
    downloader=zip_member_downloader(f"RGI60-02/{thickness_file}"),
    path="./data/model-2/RGI60-02",
)
