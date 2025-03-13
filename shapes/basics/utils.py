import logging
import random
from typing import List, Union
from dataclasses import dataclass

import numpy as np

from shapes.basics.defaults import (
    FWAV,
    SDLM,
    SDLP,
    SGRO,
    SPDB,
    SXYZ,
    Fill,
    ShapeOrigin,
)
from shapes.basics.globals import HUGE, TINY
from shapes.basics.options import Options
from shapes.designs.protolattice import Lattice
from shapes.designs.protolayer import Bilayer
from shapes.designs.protoshape import Ball, Ring, Rod
from shapes.ioports import ioconfig, iogro, iopdb
from shapes.ioports.ioxyz import read_mol_xyz
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomolecule import Molecule
from shapes.stage.protoatom import Atom
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")


def order_species(options: Options, mols_in: List[MoleculeSet]):
    ##### - Ordering species - START
    # AB: making sure the order of species is as specified in the input
    slen = -1
    if options.output.ext == SPDB:
        slen = 4

    mols_inp = []
    for i in range(len(options.molecule.names)):
        for j in range(len(mols_in)):
            if slen == 4:
                if (
                    (options.molecule.names[i])[:slen]
                    == (mols_in[j][0].getName())[:slen]
                ):
                    mols_inp.append(mols_in[j])
                    mols_inp[-1].indx = i
                    break
            elif options.molecule.names[i] == mols_in[j][0].getName():
                mols_inp.append(mols_in[j])
                mols_inp[-1].indx = i
                break
    if len(mols_in) != len(mols_inp):
        raise RuntimeError(
            "\n Numbers of read-in and expected distinct molecules (species) differ"
        )

    logger.debug(f"Read-in {mols_in}")

    mols_in = mols_inp
    ##### - Ordering species - DONE

    logger.debug(f"Ordered {mols_inp}")

    if len(mols_in) > 0:
        logger.info(
            f"Read-in M_mols = {len(mols_in)}, "
            f"Mol_Names = {[mol.name for mol in mols_in[:]]}, "
            f"N_mols = {[len(molset) for molset in mols_in]}, "
            f"N_atms = {[len(molset[0]) for molset in mols_in]}, "
            f"M_atms = {sum(len(mols) for molset in mols_in for mols in molset)}\n"
        )


def backbone_director(options: Options, mols_in: List[MoleculeSet]):
    # AB: check for the (back-)bone specs (mint/mext) and reset if needed
    isreset_mint = False
    if len(options.molecule.mint) < len(mols_in):
        logger.warning(
            f"The number of mint indices {len(options.molecule.mint)} "
            f"< {len(mols_in)} (number of species read in) - resetting ..."
        )
        options.molecule.mint = []
        isreset_mint = True
    isreset_mext = False
    if len(options.molecule.mext) < len(mols_in):
        logger.warning(
            f"The number of mext indices {len(options.molecule.mext)} "
            f"< {len(mols_in)} (number of species read in) - resetting ..."
        )
        options.molecule.mext = []
        isreset_mext = True
    if options.shape.shape.is_backboned:
        # AB: figure out the (back-)bone vectors for all species where needed
        for m in range(len(mols_in)):
            # AB: assuming atom indexing starts from 'head-group'
            # AB: take the first (usually 'heavy') atom as (back-)bone 'head'
            mbeg = 0
            mend = mols_in[m][0].nitems - 1
            if isreset_mext:
                # AB: alternative 'defaults'
                # if mols_in[m][0].name == 'SDS':
                #     mbeg = 5  # the first C(H2) on SDS
                # elif mols_in[m][0].name in {'CTA', 'DTA'}:
                #     mbeg = 13  # the first C(H2) on CTAB(s)
                # elif ...
                if mols_in[m][0].name in options.molecule.names:
                    for ia in range(mols_in[m][0].nitems):
                        if mols_in[m][0][ia].name[0:1] in ["S", "N", "C"]:
                            mbeg = ia
                            break
                options.molecule.mext.append(mbeg)
            else:
                mbeg = options.molecule.mext[m]
            # MS: if using full atom model of known molecules, can immediately identify last
            #     'heavy' atom in (back)-bone - otherwise (especially for CG representations)
            #     need to scan through particles (backwards) to find last one with a 'heavy' atom
            if isreset_mint:
                mlen = len(mols_in[m][0])
                if mols_in[m][0].name == "SDS" and mlen == 42:
                    mend = 38  # terminal C(H3) on SDS
                elif mols_in[m][0].name == "CTA" and mlen == 44:
                    mend = 40  # terminal C(H3) on C(10)TAB
                elif mols_in[m][0].name == "DTA" and mlen == 50:
                    mend = 46  # terminal C(H3) on C(12)TAB=DTAB
                elif mols_in[m][0].name in options.molecule.names:
                    for ia in range(mols_in[m][0].nitems):
                        if mols_in[m][0][mend - ia].name[0:1] in [
                            "C",
                            "N",
                            "S",
                        ]:
                            mend -= ia
                            break
                options.molecule.mint.append(mend)
            else:
                mend = options.molecule.mint[m]

            isBackOrder = options.shape.rev
            if mend < mbeg:
                isBackOrder = not isBackOrder
                mend = options.molecule.mext[m]
                mbeg = options.molecule.mint[m]

            for n in range(len(mols_in[m])):
                mols_in[m][n].setBoneBeg(mbeg)
                mols_in[m][n].setBoneEnd(mend)
                mols_in[m][n].setBoneOrder(isBackOrder)

        mpick = options.molecule.npick - 1
        if options.shape.random:
            mpick = -mpick
        logger.info(
            f"Setting molecule 'bone' indices: {options.molecule.mint} ... {options.molecule.mext} ->  "
            f"{str([mol.getBoneInt() for mols in mols_in for mol in mols])} ... "
            f"{str([mol.getBoneExt() for mols in mols_in for mol in mols])} & "
            f"({options.molecule.npick} / {mpick})\n"
        )

@dataclass
class Box:
    cbox: List[float]
    gbox: List[float]


class WriterHandler:
    def __init__(
        self, options: Options, dfout: str, rems_inp: str, rems_add: str = ""
    ) -> None:
        self.options = options
        self.dfout = dfout
        self.rems_add = rems_add
        self.rems_inp = rems_inp

    def _set_writer(self):
        if self.options.output.file[-4:] == SGRO:
            pre_rem = "GRO"
            self.writer = iogro.groFile(self.dfout, "w")
        elif self.options.output.file[-4:] == SXYZ:
            logger.info(
                f"GRO input '{self.options.input.file}' => XYZ output '{self.options.output.file}'\n"
            )
            raise NotImplementedError(f"{SXYZ} file is not written")
        elif self.options.output.file[-4:] == SPDB:
            pre_rem = "PDB"
            self.writer = iopdb.pdbFile(self.dfout, "w")
        elif (
            self.options.output.file[:6] == "CONFIG"
            or self.options.output.file[-4:] == SDLP
            or self.options.output.file[-4:] == SDLM
        ):
            pre_rem = "CONFIG"
            self.writer = ioconfig.CONFIGFile(self.dfout, "w")
        else:
            raise RuntimeError(
                f"Unrecognised output format: '{self.options.output.file}' [no extension => DL_POLY/DL_MESO CONFIG]\n"
            )

        self.rem = f"{pre_rem} coords for molecule set {self.options.molecule.setname[:-1]}{self.rems_add}"

    def write_output(  # TODO add to 632-641
        self,
        box: Box,
        mols_out: List[MoleculeSet],
    ) -> None:
        self._set_writer()
        self.writer.writeOutMols(self.rem, box.cbox, mols_out)


class ShapeGenerator:
    def __init__(self, wh: WriterHandler, box: Box, options: Options):
        self.writer_handler = wh
        self.box = box
        self.options = options
        self.cbox = None

    def _gen_waves(
        self, mols_in: List[MoleculeSet], mols_out: List[MoleculeSet]
    ):
        # surface placement
        # TODO: rework to use any input file (not just .xyz) for atom coordinates (and put into shapes.designs/protoshapes.py as a class)
        # TODO: coordinate with reworking of shapes.ioports/ioxyz.py into similar form as other input files

        atms_inp = []
        axyz_inp = []
        logger.info(
            f"Created atms_inp of {len(atms_inp)} item(s) & axyz_inp of "
            f"{len(axyz_inp)} item(s) x 3\n"
        )

        dfinp = f"{self.options.input.path}/{FWAV}"
        read_mol_xyz(dfinp, self.writer_handler.rems_inp, atms_inp, axyz_inp)

        matms = len(atms_inp)
        natms = len(axyz_inp)

        logger.info(
            f"Total number of mesh atoms  = {matms} read-in from '{dfinp}'"
        )
        logger.info(
            f"Total number of mesh points = {natms} read-in from '{dfinp}'"
        )

        # dimin = 7.0  # angstrom
        # DMIN2 = dimin*dimin
        # DMIN4 = 0.25 # nm

        # MS: all distances now in nm (including coordinates read in from xyz file)

        DMIN4 = 0.25  # nm
        atms_inc = []
        axyz_inc = []
        mmols = len(mols_in)
        logger.info(
            f"\nTotal # mols = {mmols}  with # atoms = {len(mols_in[m][0].items)} "
            f"read-in from input"
        )

        xmin = HUGE
        ymin = HUGE
        zmin = HUGE
        xmax = -HUGE
        ymax = -HUGE
        zmax = -HUGE

        logger.info(
            f"\nNumber of layers to generate msurf = {self.options.molecule.msurf} ..."
        )

        natms = 0
        latms = 0
        for ia in range(0, matms, 3):
            is_inc = True
            for ib in range(len(axyz_inc)):
                dxyz2 = (
                    (axyz_inp[ia][0] - axyz_inc[ib][0]) ** 2
                    + (axyz_inp[ia][1] - axyz_inc[ib][1]) ** 2
                    + (axyz_inp[ia][2] - axyz_inc[ib][2]) ** 2
                )
                if is_inc and dxyz2 < (self.options.shape.dmin**2):
                    is_inc = False
                    break
            if is_inc:
                latms += 1
                atms_inc.append(atms_inp[ia])
                axyz_inc.append(axyz_inp[ia])
                for isf in range(self.options.molecule.msurf):
                    mplace = 1
                    if len(self.options.molecule.norm_fracs) > 0:
                        mplace = len(self.options.molecule.norm_fracs[isf])
                    if latms == 1:
                        logger.info(
                            f"\n... generating layer {isf} with mplace = {mplace} ..."
                        )
                    iam = ia
                    iap = ia + isf + 1
                    if isf > 0:
                        iam = iap
                        iap -= 1
                        atms_inc.append(atms_inp[iam])
                        axyz_inc.append(axyz_inp[iam])
                    else:
                        atms_inc.append(atms_inp[iap])
                        axyz_inc.append(axyz_inp[iap])
                    tvec = Vec3(
                        axyz_inp[iap][0] - axyz_inp[iam][0],
                        axyz_inp[iap][1] - axyz_inp[iam][1],
                        axyz_inp[iap][2] - axyz_inp[iam][2],
                    )
                    m = 0
                    if mplace > 1:
                        frnd = random.random()
                        while frnd > self.options.molecule.norm_fracs[0][m]:
                            m += 1

                    mols_in[m][0].alignBoneToVec(
                        tvec,
                        is_flatxz=self.options.shape.fxz,
                        is_invert=self.options.shape.rev,
                        be_verbose=True,
                    )
                    self.options.molecule.mint = []
                    self.options.molecule.mext = []  # Next two lines append to list:
                    self.options.molecule.mint.append(
                        mols_in[m][0].bone_int
                    )  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
                    self.options.molecule.mext.append(
                        mols_in[m][0].bone_ext
                    )  # index of backbone exterior atom - 0 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
                    vec0 = np.array(
                        [axyz_inp[iap][0], axyz_inp[iap][1], axyz_inp[iap][2]]
                    )  # nm

                    vec0 -= tvec.arr3() * DMIN4 / tvec.norm()
                    latms2 = latms / 2
                    if (latms2 - int(latms2)) > 0.0:
                        vec0 -= tvec.arr3() * DMIN4 * 0.5 / tvec.norm()

                    mlast = len(mols_out[m].items)
                    mols_out[m].addItem(
                        Molecule(
                            mindx=mlast, aname=mols_in[m].name, atype="output"
                        )
                    )
                    iatms = len(mols_in[m][0].items)
                    for i in range(iatms):
                        vec2 = (
                            mols_in[m][0].items[i].rvec.arr3()
                            - mols_in[m][0]
                            .items[options.molecule.mext]
                            .rvec.arr3()
                        )
                        vec1 = vec2 + vec0
                        if xmin > vec1[0]:
                            xmin = vec1[0]
                        if ymin > vec1[1]:
                            ymin = vec1[1]
                        if zmin > vec1[2]:
                            zmin = vec1[2]
                        if xmax < vec1[0]:
                            xmax = vec1[0]
                        if ymax < vec1[1]:
                            ymax = vec1[1]
                        if zmax < vec1[2]:
                            zmax = vec1[2]
                        # add new molecule to the output
                        mols_out[m].items[mlast].addItem(
                            Atom(
                                aname=mols_in[m][0].items[i].name,
                                atype=mols_in[m][0].items[i].type,
                                aindx=natms,
                                arvec=list(vec1),
                            )
                        )
                        # print(f"{sname}:: Added {mols_out[m].items[mlast].items[-1]}")
                        natms += 1

        matms = len(atms_inc)

        logger.info(
            f"\nTotal number of mesh points = {len(axyz_inc)} included from '{dfinp}'\n"
        )
        logger.info(
            f"Total number of mesh atoms  = {len(atms_inc)} included from '{dfinp}'\n"
        )
        logger.info(
            f"Total number of mols atoms  = {natms} generated for '{dfinp}'\n"
        )

        fname = "config-waves_n" + str(natms) + ".xyz"
        fmode = "w"
        fcode = "utf-8"
        try:
            fio = open(fname, fmode, encoding=fcode)
        except (IOError, EOFError) as err:
            logger.error(
                f"Oops! Could not open file '{fname}'"
                f" in mode '{fmode}' - FULL STOP!!!\n"
            )
            raise err
        except Exception as e:
            logger.error(
                f"Oops! Unknown error while opening file '{fname}' "
                f"in mode '{fmode}' - FULL STOP!!!\n"
            )
            raise e
        ntot = matms
        fio.write(str(ntot) + "\n")
        fio.write("XYZ coordinates for atoms on a surface'\n")
        for m in range(ntot):
            aname = atms_inc[m]
            line = "{:>4}".format(aname) + "".join(
                "{:>14.5f}{:>15.5f}{:>15.5f}".format(*axyz_inc[m])
            )
            fio.write(line + "\n")
        fio.close()

        self.options.shape.slv_buff = 0.0
        self.box.gbox[0] = xmax - xmin
        self.box.gbox[1] = ymax - ymin
        self.box.gbox[2] = zmax - zmin

        self.box.cbox = np.array(self.box.gbox)

    def _gen_vesicle(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        rmin: float,
        ovec: Vec3,
    ):
        sfx = "nmr"
        if (
            self.options.shape.fill is Fill.RINGS
            or self.options.shape.fill is Fill.RINGS0
        ):
            rmin0 = rmin
            ballO = Ball(
                isvesicle=True,
                layers=self.options.shape.layers,
                rint=rmin0,
                dmin=self.options.shape.dmin,
                ovec=ovec,
                mols_inp=mols_in,
                mols_out=mols_out,
            )
            ballO.makeRings(
                nlring=self.options.shape.lring,
                frcl=self.options.molecule.norm_fracs,
                fill=self.options.shape.fill.name.lower(),
                is_flatxz=self.options.shape.fxz,
                is_invert=self.options.shape.rev,
                is_pinned=self.options.shape.pin,
            )

        elif self.options.shape.fill is Fill.FIBO:
            rmin0 = rmin
            ballO = Ball(
                isvesicle=True,
                layers=self.options.shape.layers,
                rint=rmin0,
                dmin=self.options.shape.dmin,
                ovec=ovec,
                mols_inp=mols_in,
                mols_out=mols_out,
            )
            ballO.makeFibo(
                nmols=self.options.shape.nmols,
                frcl=self.options.molecule.norm_fracs,
                is_flatxz=self.options.shape.fxz,
                is_invert=self.options.shape.rev,
                is_pinned=self.options.shape.pin,
            )
            sfx = "nmf"

        else:
            raise RuntimeError(
                f"Unexpected combination of shape {self.options.shape.shape} "
                f"and fill {self.options.shape.fill}"
            )

        sub = "_" + str(self.options.shape.shape)  # + '_'
        sfx += str(sum([len(ms) for ms in mols_out]))
        self.writer_handler.dfout = self.writer_handler.dfout.replace(
            sub, sub + "_" + sfx
        )  # )
        logger.info(
            f"\nReplacing '{sub}' -> '{sub + '_' + sfx}' "
            f"in the output file name ..."
        )

        rmin = ballO.getRint()
        if abs(rmin - rmin0) > TINY and self.options.shape.lring < 2:
            # AB: in case '--cavr' option was provided and rmin changed
            subr = "_" + str(self.options.shape.shape) + "_cr"
            if subr in self.writer_handler.dfout:
                rm = round(rmin * 10.0, 2)
                srm = "{:<5}".format(rm).strip().rstrip("0")
                if srm[-1:] == ".":
                    srm = srm[:-1]
                idx0 = self.writer_handler.dfout.index(subr)
                idx1 = (
                    self.writer_handler.dfout[idx0 + 1 :].index("_") + idx0 + 1
                )
                idx2 = (
                    self.writer_handler.dfout[idx1 + 1 :].find("A") + idx1 + 2
                )
                if idx2 > len(self.writer_handler.dfout):
                    idx2 = -1
                elif idx2 < 0:
                    idx2 = (
                        self.writer_handler.dfout[idx1 + 1 :].rfind(".")
                        + idx1
                        + 1
                    )
                subr = self.writer_handler.dfout[idx1:idx2]
                subn = "_cr" + srm + "A"
                logger.info(
                    f"\nReplacing '{subr}' -> '{subn}' "
                    f"in the output file name ..."
                )
                self.writer_handler.dfout = self.writer_handler.dfout.replace(
                    subr, subn
                )

        nmball = sum([len(ms) for ms in mols_out])
        if ballO.getNmols() != nmball:
            logger.warning(
                f"\nInconsistent Nmols = {ballO.getNmols()} != {nmball} !.."
            )

        logger.info(
            f"\nTotal number of molecules = {sum(len(mols) for mols in mols_out)}"
        )
        logger.info(
            f"Molecule distribution = {[len(mols) for mols in mols_out]}"
        )

        bmax = max(self.box.gbox[:3])
        for j in range(min(3, len(self.box.gbox))):
            self.box.gbox[j] = bmax

    def _gen_ball(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        rmin: float,
        ovec: Vec3,
    ):
        rmin0 = rmin
        sfx = "nmr"
        ballO = Ball(
            rint=rmin0,
            dmin=self.options.shape.dmin,
            ovec=ovec,
            mols_inp=mols_in,
            mols_out=mols_out,
        )

        if (
            self.options.shape.fill is Fill.RINGS
            or self.options.shape.fill is Fill.RINGS0
        ):
            ballO.makeRings(
                nlring=self.options.shape.lring,
                frcl=self.options.molecule.norm_fracs,
                fill=self.options.shape.fill.name.lower(),
                is_flatxz=self.options.shape.fxz,
                is_invert=self.options.shape.rev,
                is_pinned=self.options.shape.pin,
            )

        elif self.options.shape.fill is Fill.FIBO:
            ballO.makeFibo(
                nmols=self.options.shape.nmols,
                frcl=self.options.molecule.norm_fracs,
                is_flatxz=self.options.shape.fxz,
                is_invert=self.options.shape.rev,
                is_pinned=self.options.shape.pin,
            )
            sfx = "nmf"

        sub = "_" + str(self.options.shape.shape)  # + '_'
        sfx += str(sum([len(ms) for ms in mols_out]))
        self.writer_handler.dfout = self.writer_handler.dfout.replace(
            sub, sub + "_" + sfx
        )  # )
        logger.info(
            f"\nReplacing '{sub}' -> '{sub + '_' + sfx}' "
            f"in the output file name ..."
        )

        rmin = ballO.getRint()
        if abs(rmin - rmin0) > TINY and self.options.shape.lring < 2:
            # AB: in case '--cavr' option was provided and rmin changed
            subr = "_" + str(self.options.shape.shape) + "_cr"
            if subr in self.writer_handler.dfout:
                rm = round(rmin * 10.0, 2)
                srm = "{:<5}".format(rm).strip().rstrip("0")
                if srm[-1:] == ".":
                    srm = srm[:-1]

                idx0 = self.writer_handler.dfout.index(subr)
                idx1 = (
                    self.writer_handler.dfout[idx0 + 1 :].index("_") + idx0 + 1
                )
                idx2 = (
                    self.writer_handler.dfout[idx1 + 1 :].find("A") + idx1 + 2
                )
                if idx2 > len(self.writer_handler.dfout):
                    idx2 = -1
                elif idx2 < 0:
                    idx2 = (
                        self.writer_handler.dfout[idx1 + 1 :].rfind(".")
                        + idx1
                        + 1
                    )
                subr = self.writer_handler.dfout[idx1:idx2]
                subn = "_cr" + srm + "A"
                logger.info(
                    f"\nReplacing '{subr}' -> '{subn}' "
                    f"in the output file name ..."
                )
                self.writer_handler.dfout = self.writer_handler.dfout.replace(
                    subr, subn
                )

        nmball = sum([len(ms) for ms in mols_out])
        if ballO.getNmols() != nmball:
            logger.info(
                f"\nInconsistent Nmols = {ballO.getNmols()} != {nmball} !.."
            )

        logger.info(
            f"\nTotal number of molecules = {sum(len(mols) for mols in mols_out)}"
        )
        logger.info(
            f"Molecule distribution = {[len(mols) for mols in mols_out]}\n"
        )

        bmax = max(self.box.gbox[:3])
        for j in range(min(3, len(self.box.gbox))):
            self.box.gbox[j] = bmax

    def _gen_rod(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        rmin: float,
        ovec: Vec3,
    ):
        shape = Rod(
            nturns=self.options.shape.turns,
            rint=rmin,
            dmin=self.options.shape.dmin,
            ovec=ovec,
            mols_inp=mols_in,
            mols_out=mols_out,
        )
        shape.makeNew(
            nlring=self.options.shape.lring,
            frcs=self.options.molecule.norm_fracs,
            is_flatxz=self.options.shape.fxz,
            is_invert=self.options.shape.rev,
        )

        sfx = "nmr"
        sub = "_" + str(shape)  # +'_'
        sfx += str(sum([len(ms) for ms in mols_out]))
        self.writer_handler.dfout = self.writer_handler.dfout.replace(
            sub, sub + "_" + sfx
        )  # )

        logger.info(
            f"\nReplacing '{sub}' -> '{sub + '_' + sfx}' "
            f"in the output file name ..."
        )

    def _gen_bilayer(
        self, mols_in: List[MoleculeSet], mols_out: List[MoleculeSet]
    ):
        shape = Bilayer(
            mols_inp=mols_in, mols_out=mols_out, nside=self.options.shape.nside
        )
        shape.make(zsep=self.options.shape.zsep, dmin=self.options.shape.dmin)

    def _gen_lattice(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        ovec: Vec3,
    ):
        shape = Lattice(
            nx=self.options.shape.nlatx,
            ny=self.options.shape.nlaty,
            nz=self.options.shape.nlatz,
            ovec=ovec,
        )
        shape.make(
            gbox=self.gbox,
            mols_inp=mols_in,
            mols_out=mols_out,
            alpha=self.options.shape.alpha,
            theta=self.options.shape.theta,
            hbuf=self.options.shape.slv_buff,
            ishape=self.options.shape.shape.ishape,
        )
        for mols in mols_out:
            logger.debug(f"{mols}, {len(mols)}")

    def _gen_ring(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        rmin: float,
        ovec: Vec3,
    ):
        shape = Ring(
            rint=rmin,
            dmin=self.options.shape.dmin,
            ovec=ovec,
            mols_inp=mols_in,
            mols_out=mols_out,
        )

        shape.makeNew(
            alpha=self.options.shape.alpha,
            theta=self.options.shape.theta,
            nmols=self.options.shape.lring,
            frcs=self.options.molecule.norm_fracs,
            is_flatxz=self.options.shape.fxz,
            is_invert=self.options.shape.rev,
        )

    def generate(
        self,
        mols_in: List[MoleculeSet],
        mols_out: List[MoleculeSet],
        rmin: float,
        ovec: Union[Vec3, None] = None,
    ) -> None:
        """Changes the state of mols_out"""

        if ovec is None:
            ovec = Vec3()

        if self.options.shape.shape.is_waves:
            self._gen_waves(mols_in, mols_out)

        elif self.options.shape.shape.is_vesicle:
            self._gen_vesicle(mols_in, mols_out, rmin, ovec)

        elif self.options.shape.shape.is_ball:
            self._gen_ball(mols_in, mols_out, rmin, ovec)

        elif self.options.shape.shape.is_rod:
            self._gen_rod(mols_in, mols_out, rmin, ovec)

        elif self.options.shape.shape.is_bilayer:
            self._gen_bilayer(mols_in, mols_out)

        elif self.options.shape.shape.is_lattice:
            self._gen_lattice(mols_in, mols_out, ovec)

        elif self.options.shape.shape.is_ring:
            self._gen_ring(mols_in, mols_out, rmin, ovec)

        else:
            logger.warning(
                f"The shape {self.options.shape.shape} is unknown to the generator"
            )

        logger.info(
            f"\nTotal number of molecules = {sum(len(mols) for mols in mols_out)}\n"
        )
        logger.info(
            f"Molecule distribution = {[len(mols) for mols in mols_out]}\n"
        )


class StructurePlacer:
    def __init__(
        self,
        mols_out: List[MoleculeSet],
        box: Box,
        options: Options,
        rlen: float = 1.0,
        sname: str = "mols_out",
        stype: str = "output",
    ):
        self.rlen = rlen
        self.options = options
        self.box = box

        molsys = MolecularSystem(
            sname=sname, stype=stype, molsets=mols_out, vbox=self.box.gbox
        )

        mtot = molsys.getMass()
        isElemMass = molsys.setMassElems()
        if not isElemMass:
            logger.warning(
                f"\nMolSys failed to reset mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )
        else:
            logger.info(
                f"MolSys resetting mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )

        self.molsys = molsys

    def place(self) -> None:
        # AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
        if self.options.input.smiles:
            # MS: convert angstroms used for SMILES creation to appropriate lengthscale for
            #     required output file - nm for GRO files, DPD lengthscales for DL_MESO CONFIG
            #     (lenscale will retain angstroms for xyz, PDB and DL_POLY CONFIG)
            if self.options.output.file[-4:] == SGRO:
                rcom, rcog = self.molsys.getRvecsScaled(
                    rscale=0.1, isupdate=True
                )
            else:
                lenscale = self.options.shape.ldpd  # defaults to 0.1 (nm)
                self.rlen = 1.0 / lenscale
                rcom, rcog = self.molsys.getRvecsScaled(
                    rscale=0.1 * self.rlen, isupdate=True
                )
        elif self.options.output.file[-4:] != SGRO:
            # MS: if not using GRO file as output, convert nm to angstroms
            #     (xyz, PDB, DL_POLY CONFIG) or DPD lengthscales (DL_MESO CONFIG)
            lenscale = self.options.shape.ldpd
            self.rlen = 1.0 / lenscale
            rcom, rcog = self.molsys.getRvecsScaled(
                rscale=self.rlen, isupdate=True
            )
        else:
            # MS: if using GRO file as output, retain nm as lengthscale
            #     but still calculate Rcom and Rcog for entire system
            # rcom = molsys.items[0].getRcom(isupdate=True)
            # rcog = molsys.items[0].getRcog(isupdate=True)
            # print(f"\n{sname}::main(): MolSys initial Rcom[0] = {rcom}")
            # print(f"{sname}::main(): MolSys initial Rcog[0] = {rcog}")
            # if len(molsys) > 1:
            #     rcom = molsys.items[1].getRcom(isupdate=True)
            #     rcog = molsys.items[1].getRcog(isupdate=True)
            #     print(f"\n{sname}::main(): MolSys initial Rcom[1] = {rcom}")
            #     print(f"{sname}::main(): MolSys initial Rcog[1] = {rcog}")
            rcom, rcog = self.molsys.getRvecs(isupdate=True)

        # MS: all distances and box sizes from this point onwards using and reporting
        # in correct units for output file
        logger.info(f"\nMolSys initial Rcom = {rcom}")
        logger.info(f"MolSys initial Rcog = {rcog}")

        self._move_structure(rcom, rcog)
        

    def _move_structure(self, rcom, rcog) -> None:
        # AB: center the system at the origin and apply solvation buffer
        bmin, bmax = self.molsys.getDims()

        cbox = np.array(bmax) - np.array(bmin)
        logger.debug(f"MolSys cbox before solvbuffer = {cbox}\n")

        borg = (np.array(bmax) + np.array(bmin)) * 0.5
        rcob = Vec3(*borg)

        # AB: allow for shape_options.abs_slv_buff=0.0 (exactly)
        sbuf = self.options.shape.abs_slv_buff  # abs(shape_options.slv_buff)
        if sbuf > 0.00001:
            if self.options.shape.shape.is_bilayer:
                cbox[2] += sbuf * self.rlen
            else:
                cbox += np.array([sbuf, sbuf, sbuf]) * self.rlen

            if self.options.shape.slv_buff < -TINY:
                # AB: set box size(s) to max (only if max differs < 1%)
                maxb = max(cbox)
                maxr = 1.01
                if maxb / cbox[0] < maxr:
                    cbox[0] = maxb
                if maxb / cbox[1] < maxr:
                    cbox[1] = maxb
                if maxb / cbox[2] < maxr:
                    cbox[2] = maxb
        logger.debug(f"MolSys cbox after solvbuffer = {cbox}\n")

        hbox = cbox * 0.5
        obox = hbox  # set to [0.,0.,0.] in non-Gromacs cases
        if self.rlen > 1.0:
            obox = np.array([0.0] * 3)

        if len(self.options.shape.offset) == 3:
            rvoff = self.options.shape.offset
            if abs(rvoff[0]) + abs(rvoff[1]) + abs(rvoff[2]) < TINY:
                shift = -Vec3(*obox)
            else:
                shift = Vec3(*rvoff)
            # print(f"\n{sname}::main(): MolSys will move structure "
            #       f"by offset {np.array(shift)} ...")
        else:
            shift = Vec3()

        logger.debug(
            f"MolSys rcob = {list(rcob)}\n"
            f"MolSys hbox = {hbox}\n"
            f"MolSys orig = {obox} + {list(shift)}"
        )

        # AB: just a test
        rcom_pbc, rcog_pbc = self.molsys.getRvecs(
            isupdate=True, box=cbox, isMolPBC=True
        )
        logger.info(f"\nMolSys *PBC* Rcom = {rcom_pbc}")
        logger.info(f"MolSys *PBC* Rcog = {rcog_pbc}")

        if self.options.shape.origin is ShapeOrigin.COB:
            self.molsys.moveBy(shift - rcob)
            logger.info(
                f"MolSys placing bounding box at {np.array(shift+obox)} ..."
            )
            rcom += shift - rcob
            rcog += shift - rcob
        elif self.options.shape.origin is ShapeOrigin.COG:
            self.molsys.moveBy(shift - rcog)
            logger.info(
                f"MolSys placing structure COG at {np.array(shift+obox)} ..."
            )
            rcob += shift - rcog
            rcom += shift - rcog
        elif self.options.shape.origin is ShapeOrigin.COM:
            self.molsys.moveBy(shift - rcom)
            logger.info(
                f"MolSys placing structure COM at {np.array(shift+obox)} ..."
            )
            rcob += shift - rcom
            rcog += shift - rcom

        rcom, rcog = self.molsys.getRvecs(
            isupdate=True, box=cbox, isMolPBC=True
        )

        # AB: just a test
        logger.debug(f"MolSys *PBC* Rcom = {self.molsys.getRcomPBC(cbox)}")
        logger.debug(f"MolSys *PBC* Rcog = {self.molsys.getRcogPBC(cbox)}")

        logger.debug(f"MolSys final Rcob = {rcob+obox}")
        logger.debug(f"MolSys final Rcom = {rcom+obox}")
        logger.debug(f"MolSys final Rcog = {rcog+obox}\n")

        self.box.cbox = cbox