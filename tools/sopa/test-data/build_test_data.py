#!/usr/bin/env python3
"""Build the small SpatialData fixtures used by the tests of this tool suite.

The upstream tutorial objects on Zenodo are 4-5 MB each, and every test spent more
time uploading one of them into the history (which occasionally timed out) than
running the tool. This script builds a minimal, equivalent object so that the tests
can use a local file of a few KB instead.

Run with an environment that has `spatialdata` (conda-forge):

    mamba create -p /tmp/sd -c conda-forge spatialdata python=3.11
    PATH=/tmp/sd/bin:$PATH python build_test_data.py

The fixtures are written next to this script.
"""

import os
import shutil
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
import spatialdata as sd
from geopandas import GeoDataFrame
from shapely.geometry import Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, ".build")


def make_points(prefix, coords):
    df = pd.DataFrame(coords, columns=["x", "y"], index=[f"{prefix}_{i}" for i in range(len(coords))])
    return sd.models.PointsModel.parse(df)


def make_shapes(prefix, squares):
    geoms = [Polygon([(x, y), (x + s, y), (x + s, y + s), (x, y + s)]) for x, y, s in squares]
    gdf = GeoDataFrame({"geometry": geoms}, index=[f"{prefix}_{i}" for i in range(len(geoms))])
    return sd.models.ShapesModel.parse(gdf)


def make_image(channels, size):
    rng = np.random.RandomState(0)
    arr = rng.randint(0, 255, (len(channels), size, size), dtype=np.uint8)
    return sd.models.Image2DModel.parse(arr, dims=("c", "y", "x"), scale_factors=[2], c_coords=list(channels))


def make_table(region, n, columns):
    ids = [f"{region}_{i}" for i in range(n)]
    obs = pd.DataFrame({"region": [region] * n, "instance_id": ids}, index=ids)
    adata = ad.AnnData(
        X=np.arange(n * len(columns), dtype=float).reshape(n, len(columns)) / 10,
        obs=obs,
        var=pd.DataFrame(index=list(columns)),
    )
    return sd.models.TableModel.parse(adata, region=region, region_key="region", instance_key="instance_id")


def write(sdata, archive):
    """Write a SpatialData object as <archive> containing spatialdata.zarr/."""
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    cwd = os.getcwd()
    os.chdir(WORK)
    try:
        sdata.write("spatialdata.zarr", overwrite=True)
        target = os.path.join(cwd, archive)
        if os.path.exists(target):
            os.remove(target)
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as zf:
            for root, _, files in os.walk("spatialdata.zarr"):
                for name in files:
                    path = os.path.join(root, name)
                    zf.write(path, path)
    finally:
        os.chdir(cwd)
        shutil.rmtree(WORK, ignore_errors=True)
    print(f"{archive}: {os.path.getsize(os.path.join(cwd, archive))} bytes")


def main():
    transcripts = [(10.5, 10.5), (12.0, 11.5), (20.0, 20.0), (21.5, 22.0),
                   (30.0, 30.0), (42.5, 40.5), (60.0, 60.0), (61.0, 62.0)]
    nuclei = [(10.0, 10.0, 5.0), (20.0, 20.0, 5.0), (30.0, 30.0, 5.0)]

    # The tools are told apart by the element names they look up in the input, so
    # provide one small element per name the tools of this suite accept.
    sdata = sd.SpatialData(
        images={"image": make_image(["DAPI", "CK"], 64)},
        points={"transcripts": make_points("transcript", transcripts)},
        # sopa only accepts boundaries named after one of its segmentation methods
        shapes={"cellpose_boundaries": make_shapes("cellpose", nuclei)},
        tables={"table": make_table("cellpose_boundaries", 3, ["transcript_count"])},
    )
    write(sdata, "mini.spatialdata.zip")


if __name__ == "__main__":
    main()
