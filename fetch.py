import zipfile
import pooch


bed_data_doi = "10.5281/zenodo.24764862"
filename = pooch.retrieve(
    url=f"doi:{bed_data_doi}/basalsurf.tif",
    known_hash="md5:5af84350f22f8b9f05bc42c952b9ca02",
    progressbar=True,
    path="./data",
)

