#!/usr/bin/env python
#
# download some test data to run example notebook
#
# Author: M. Giomi (matteo.giomi@desy.de)

import os
from shutil import unpack_archive
from urllib.request import urlretrieve


class MQC:
    def download(
        datadir="./testdata/milliquas",
        fname="heasarc_milliquas.tdat.gz",
        overwrite=False,
    ):
        print("downloading the million quasar catalog:")
        print("ref: https://heasarc.gsfc.nasa.gov/W3Browse/all/milliquas.html")

        if not os.path.isdir(datadir):
            print(f"creating testdata directory: {datadir}")
            os.makedirs(datadir)

        dest = os.path.join(datadir, fname)
        if (not os.path.isfile(dest)) and (not overwrite):
            urlretrieve(
                "https://desycloud.desy.de/index.php/s/AsxkEJUJ8LrgJkd/download", dest
            )
            print(f"succesfully downloaded the MQC to {dest}")
        else:
            print(f"found test MQC data in {dest}. Use overwrite to re-download it.")
        return dest


class PS1Small:
    def download(datadir="./testdata/PS1DR1_test", overwrite=False):
        print("downloading few PS1 DR1 MeanObject table files.")
        print("ref: https://panstarrs.stsci.edu/")

        if not os.path.isdir(datadir):
            print(f"creating testdata directory: {datadir}")
            os.makedirs(datadir)
        if not os.listdir(datadir) and (not overwrite):
            tmp = os.path.join(datadir, "tmp_PS1DR1_test.zip")
            urlretrieve(
                "https://desycloud.desy.de/index.php/s/3AAJ30J7YZ7dH43/download", tmp
            )
            datadir_parent = os.path.abspath(os.path.join(datadir, os.pardir))
            unpack_archive(tmp, datadir_parent)
        else:
            print(
                f"found test PS1DR1 data in {datadir}. Use overwrite to re-download it."
            )
        return datadir
