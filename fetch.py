import pooch

# Fetch the bed DEM from the Zenodo archive.
bed_data_doi = "10.5281/zenodo.24764862"
pooch.retrieve(
    fname="basalsurf.tif",
    url=f"doi:{bed_data_doi}/basalsurf.tif",
    known_hash="md5:5af84350f22f8b9f05bc42c952b9ca02",
    progressbar=True,
    path="./data",
)

# Fetch the Farinotti & Huss ice thickness estimates. We only want the results
# from model 2; the ensemble average is trash.
eth_url = "https://www.research-collection.ethz.ch"
emmons_rgi = 14297
ident = "ef49b5e9-06bd-47cc-b63d-e04d94852549"
pooch.retrieve(
    fname="results_model_2.zip",
    url=f"{eth_url}/server/api/core/bitstreams/{ident}/content",
    known_hash="md5:a847bf465f4bffe4673a5c8a915e8690",
    processor=pooch.Unzip(
        members=[f"RGI60-02/thickness_RGI60-02.{emmons_rgi}.tif"],
        extract_dir="./model-2",
    ),
    progressbar=True,
    path="./data",
)
