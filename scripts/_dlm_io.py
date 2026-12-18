"""Shared binary and text I/O helpers for ``dlm_*`` workflow scripts."""

from __future__ import annotations

import logging
import math
import sys

import numpy as np

from shapes.basics.functions import timing

logger = logging.getLogger("__main__")


@timing
def read_export_prepare(filename: str, byteswap: bool, *, include_text: bool = True):
    """Read header metadata from a DL_MESO_DPD ``export`` file."""
    bo = sys.byteorder
    if bo == "big":
        ri = "<i" if byteswap else ">i"
        rd = "<d" if byteswap else ">d"
        if byteswap:
            bo = "little"
    else:
        ri = ">i" if byteswap else "<i"
        rd = ">d" if byteswap else "<d"
        if byteswap:
            bo = "big"

    intsize = 4
    realsize = 8
    text = ""
    nsyst = nusyst = 0

    try:
        with open(filename, "rb") as fr:
            text = fr.read(80).decode("ascii")
            nsyst, nusyst = np.fromfile(fr, dtype=np.dtype(ri), count=2)
    except OSError:
        logger.error("Cannot open export file")

    if include_text:
        return bo, ri, rd, intsize, realsize, text, nsyst, nusyst
    return bo, ri, rd, intsize, realsize, nsyst, nusyst


@timing
def read_export_configuration(
    filename: str,
    bo: str,
    ri: str,
    rd: str,
    intsize: int,
    realsize: int,
    *,
    return_mode: str = "basic",
):
    """Read particle coordinates, velocities, and forces from a DL_MESO_DPD ``export`` file."""
    with open(filename, "rb") as fr:
        fr.seek(80, 0)
        nbeads, _nubeads = np.fromfile(fr, dtype=np.dtype(ri), count=2)
        time, temp, dimx, dimy, dimz, shrdx, shrdy, shrdz = np.fromfile(
            fr, dtype=np.dtype(rd), count=8
        )
        gloindex = np.fromfile(fr, dtype=np.dtype(ri), count=3 * nbeads)

        particledata = []
        for i in range(nbeads):
            partdata = gloindex[3 * i : 3 * (i + 1)].tolist()
            framedata = np.fromfile(fr, dtype=np.dtype(rd), count=9)
            partdata += tuple(framedata)
            particledata.append(partdata)

    particledata.sort(key=lambda x: x[0])

    if return_mode == "full":
        return time, temp, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata
    if return_mode == "no_time":
        return dimx, dimy, dimz, particledata
    return time, dimx, dimy, dimz, particledata


@timing
def read_history_prepare(filename: str):
    """Inspect header framing and endianness of a binary DL_MESO_DPD ``HISTORY`` file."""
    bo = sys.byteorder
    if bo == "big":
        ri = ">i"
        rd = ">"
    else:
        ri = "<i"
        rd = "<"

    intsize = 4
    longintsize = 8
    realsize = 8
    filesize = 0
    numframe = 0
    nsteplast = 0

    try:
        with open(filename, "rb") as fr:
            endcheck = int.from_bytes(fr.read(intsize), byteorder=bo) == 1
            if not endcheck:
                if bo == "big":
                    bo = "little"
                    ri = "<i"
                    rd = "<"
                else:
                    bo = "big"
                    ri = ">i"
                    rd = ">"
                fr.seek(0, 0)
                endcheck = int.from_bytes(fr.read(intsize), byteorder=bo) == 1
                if not endcheck:
                    sys.exit("ERROR: Cannot read HISTORY file")

            realsize = int.from_bytes(fr.read(intsize), byteorder=bo)
            filesize = int.from_bytes(fr.read(longintsize), byteorder=bo)
            numframe = int.from_bytes(fr.read(intsize), byteorder=bo)
            nsteplast = int.from_bytes(fr.read(intsize), byteorder=bo)
            rd += "f" if realsize == 4 else "d"
    except OSError:
        logger.error("Cannot open HISTORY file")

    return bo, ri, rd, intsize, longintsize, realsize, filesize, numframe, nsteplast


@timing
def read_history_header(
    filename: str,
    bo: str,
    ri: str,
    rd: str,
    intsize: int,
    longintsize: int,
    realsize: int,
    numframe: int,
    *,
    extended: bool = False,
):
    """Read species, molecule, particle, and frame offset metadata from ``HISTORY``."""
    with open(filename, "rb") as fr:
        fr.seek(4 * intsize + longintsize, 0)
        text = fr.read(80).decode("ascii")
        numspe, nmoldef, nusyst, nsyst, numbonds, keytrj, srfx, srfy, srfz = np.fromfile(
            fr, dtype=np.dtype(ri), count=9
        )

        speciesprop = []
        for _ in range(numspe):
            namspe = fr.read(8).decode("ascii").strip()
            mass, rc, qi = np.fromfile(fr, dtype=np.dtype(rd), count=3)
            lfrzn = int.from_bytes(fr.read(intsize), byteorder=bo) > 0
            speciesprop.append([namspe, mass, rc, qi, lfrzn])

        moleculeprop = [fr.read(8).decode("ascii").strip() for _ in range(nmoldef)]

        particleprop = []
        for _ in range(nsyst):
            glob, spec, mole, chain = np.fromfile(fr, dtype=np.dtype(ri), count=4)
            particleprop.append([glob, spec, mole, chain])
        particleprop.sort(key=lambda x: x[0])

        bondtable = []
        for _ in range(numbonds):
            bond1, bond2 = np.fromfile(fr, dtype=np.dtype(ri), count=2)
            bondtable.append([min(bond1, bond2), max(bond1, bond2)])

        surfaceprop = [srfx, srfy, srfz]
        headerpos = fr.tell()
        framesize = 7 * realsize + intsize + nsyst * intsize + nsyst * 3 * (keytrj + 1) * realsize
        timefirst = np.fromfile(fr, dtype=np.dtype(rd), count=1)[0]
        fr.seek(headerpos + (numframe - 1) * framesize, 0)
        timelast = np.fromfile(fr, dtype=np.dtype(rd), count=1)[0]

    if extended:
        return (
            nsyst,
            nusyst,
            timefirst,
            timelast,
            text,
            keytrj,
            surfaceprop,
            speciesprop,
            moleculeprop,
            particleprop,
            bondtable,
            framesize,
            headerpos,
        )
    return nsyst, nusyst, keytrj, speciesprop, moleculeprop, particleprop, framesize, headerpos


def read_history_frame(
    filename: str,
    ri: str,
    rd: str,
    framenum: int,
    framesize: int,
    headerpos: int,
    keytrj: int,
    *,
    include_shear: bool = False,
):
    """Read a single trajectory frame from a DL_MESO_DPD ``HISTORY`` file."""
    with open(filename, "rb") as fr:
        fr.seek(headerpos + framenum * framesize, 0)
        time = float(np.fromfile(fr, dtype=np.dtype(rd), count=1)[0])
        nbeads = int(np.fromfile(fr, dtype=np.dtype(ri), count=1)[0])
        dimx, dimy, dimz, shrdx, shrdy, shrdz = np.fromfile(
            fr, dtype=np.dtype(rd), count=6
        )
        gloindex = np.fromfile(fr, dtype=np.dtype(ri), count=nbeads)

        particledata = []
        for i in range(nbeads):
            partdata = gloindex[i : i + 1].tolist()
            framedata = np.fromfile(fr, dtype=np.dtype(rd), count=(keytrj + 1) * 3)
            partdata += tuple(framedata)
            particledata.append(partdata)

    particledata.sort(key=lambda x: x[0])
    if include_shear:
        return time, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata
    return time, dimx, dimy, dimz, particledata


@timing
def read_output_prepare(filename: str):
    """Scan a DL_MESO_DPD ``OUTPUT`` file for run step bounds and column names."""
    try:
        with open(filename, encoding="utf-8") as file:
            content = file.read().splitlines()

        numlines = len(content)
        startrun = -1
        startstep = -1
        numstep = 0
        termstep = 0
        datanames = []
        terminate = False

        if numlines > 0:
            for line in range(numlines):
                if "---" in content[line]:
                    startrun = line
                    break

        if startrun > -1:
            names = content[startrun + 1].split()
            datanames = names[1:]
            words = content[startrun + 3].split()
            if len(words) > 0:
                startstep = int(words[0])

        if startstep > -1:
            for line in range(startrun, numlines):
                if "---" in content[line] and line + 3 < numlines:
                    if "---" in content[line + 3]:
                        numstep += 1
                elif "run terminating" in content[line]:
                    terminate = True
                    if line + 3 <= numlines:
                        words = content[line + 3].split()
                        termstep = int(words[4])
                    break
    except FileNotFoundError:
        numlines = 0
        startrun = -1
        startstep = -1
        termstep = 0
        numstep = 0
        datanames = []
        terminate = False

    return numlines, startrun, startstep, termstep, numstep, terminate, datanames


@timing
def read_output_run(filename: str, startrun: int, terminate: bool):
    """Read time-series properties and summary statistics from ``OUTPUT``."""
    with open(filename, encoding="utf-8") as file:
        content = file.read().splitlines()

    numlines = len(content)
    rundata = []
    avelines = 0

    for line in range(startrun, numlines):
        if "---" in content[line] and line + 3 < numlines:
            if "---" in content[line + 3]:
                words = content[line + 1].split()
                timestep = int(words[0])
                instantdata = list(map(float, words[1:]))
                words = content[line + 2].split()
                walltime = float(words[0])
                runningdata = list(map(float, words[1:]))
                data = [timestep, walltime]
                data += instantdata
                data += runningdata
                rundata.append(data)
        elif "run terminating" in content[line]:
            avelines = line
            break

    rundata = np.array(rundata)
    averages = []
    fluctuations = []
    datanames = []
    totaltensor = False
    numtensor = 0
    finished = False

    if avelines > 0:
        for line in range(avelines, numlines):
            if "---" in content[line] and line + 2 < numlines:
                if "---" in content[line + 2]:
                    names = content[startrun + 1].split()
                    datanames = names[1:]
                    words = content[line + 3].split()
                    averages.extend(list(map(float, words)))
                    words = content[line + 4].split()
                    fluctuations.extend(list(map(float, words)))
            elif (
                "average conservative" in content[line]
                or "average dissipative" in content[line]
                or "average random" in content[line]
                or "average kinetic" in content[line]
            ):
                for offset in (2, 3, 4):
                    data = list(map(float, content[line + offset].split()))
                    averages.extend(data[0:3])
                    fluctuations.extend(data[3:6])
                numtensor += 1
                suffix = {"conservative": "c", "dissipative": "d", "random": "r", "kinetic": "k"}
                key = next(k for k in suffix if k in content[line])
                tag = suffix[key]
                datanames += [
                    f"p_{comp}^{tag}"
                    for comp in ("xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz")
                ]
            elif "average overall" in content[line]:
                totaltensor = True
                for offset in (2, 3, 4):
                    data = list(map(float, content[line + offset].split()))
                    averages.extend(data[0:3])
                    fluctuations.extend(data[3:6])
                datanames += [
                    f"p_{comp}"
                    for comp in ("xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz")
                ]
            elif "Many thanks for using DL_MESO_DPD for your work" in content[line]:
                finished = True

    if not totaltensor and numtensor == 4:
        avetottensor = [0.0] * 9
        flutottensor = [0.0] * 9
        for i in range(9):
            avetottensor[i] += (
                averages[-36 + i] + averages[-27 + i] + averages[-18 + i] + averages[-9 + i]
            )
            flutottensor[i] += math.sqrt(
                fluctuations[-36 + i] ** 2
                + fluctuations[-27 + i] ** 2
                + fluctuations[-18 + i] ** 2
                + fluctuations[-9 + i] ** 2
            )
        averages.extend(avetottensor)
        fluctuations.extend(flutottensor)
        datanames += [
            f"p_{comp}" for comp in ("xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz")
        ]

    return rundata, averages, fluctuations, datanames, finished
