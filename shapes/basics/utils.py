import logging
import random
from dataclasses import dataclass
from typing import List, Union, Tuple

import numpy as np

from shapes.basics.defaults import (
    CONFIG_BASE,
    FIELD_BASE,
    FWAV,
    SDLM,
    SDLP,
    SGRO,
    SPDB,
    SXYZ,
    Fill,
    ShapeOrigin,
)
from shapes.basics.functions import pbc
from shapes.basics.globals import HUGE, TINY
from shapes.basics.options import Options, Listener, ValidatedAttrs
from shapes.designs.protolattice import Lattice
from shapes.designs.protolayer import Bilayer
from shapes.designs.protoshape import Ball, Ring, Rod
from shapes.designs.smiles import Smiles, smlFile
from shapes.ioports import ioconfig, iofield, iogro, iopdb
from shapes.ioports.ioxyz import read_mol_xyz
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")


class LogListener(Listener):
    """Dumps update messages to logger 
    """
    def update(self, o: object, name: str, error: Union[Exception, None] = None) -> None:
        """Log message if an attribute validation in
        :class:`shapes.basics.options.ValidatedAttrs` updates or fails.
        """
        if error is None:
            logger.debug(
                f"Attribute {name} was auto-updated to {getattr(o, name)}"
                " due to the changes in one of it's prime attributes"
            )
        else:
            logger.error(f"While validating {name} an error has occured: {error}")


@dataclass
class Box:
    cbox: List[float]
    gbox: List[float]


class WriterHandler:
    def __init__(self, options: Options, rems_add: str = "") -> None:
        self.options = options
        options.output.construct_output_name(options.shape, options.molecule)

        self.dfout = options.output.full_path
        # Remark / comment lines from the input file if any
        self.rems_add = rems_add
        if options.input.smiles:
            self.rems_add = " from SMILES"
        self.writer = None

    def _set_writer(self):
        if self.options.output.file[-4:] == SGRO:
            pre_rem = "GRO"
            self.writer = iogro.groFile(self.dfout, "w")
        elif self.options.output.file[-4:] == SXYZ:
            logger.info(
                f"GRO input '{self.options.input.file}' => XYZ output '{self.options.output.file}'\n"
            )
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

        self.rem = f"{pre_rem} coords for molecule set {self.options.molecule.setname}{self.rems_add}"

    def write_output(  # TODO add to 632-641
        self, mols_out: List[MoleculeSet], box: Box
    ) -> None:
        self._set_writer()
        if self.writer is not None:
            self.writer.writeOutMols(self.rem, box.cbox, mols_out)
            self.writer.close()


class ReaderHandler:
    def __init__(self, options: Options, rems_inp: Union[List, None] = None):
        self.dfinp = options.input.full_path
        self.options = options
        if rems_inp is None:
            self.rems_inp = []
        else:
            self.rems_inp = rems_inp
        self.mols_in: List[MoleculeSet] = []
        logger.info(f"Created {self.mols_in} - empty input list of species")

    def _read_sgro(self):
        fgro = iogro.groFile(self.dfinp)
        fgro.readInMols(
            self.rems_inp,
            self.mols_in,
            self.box.gbox,
            tuple(self.options.molecule.names),
            tuple(self.options.molecule.molids),
        )

        hbox = 0.0
        if len(self.box.gbox) > 0:
            hbox = np.array(self.box.gbox) * 0.5
            logger.debug(
                "Read-in GRO box: "
                + "({:>8.3f}{:>8.3f}{:>8.3f})".format(*self.box.gbox)
                + "; "
                + "({:>8.3f}{:>8.3f}{:>8.3f})".format(*hbox)
            )  # +"\n")

            self.box.cbox = np.array(self.box.gbox)

            self.options.shape.inpbox = True
            if not self.options.shape.inpbox:
                self.box.gbox[0] = 0.0
                self.box.gbox[1] = 0.0
                self.box.gbox[2] = 0.0

            logger.debug(
                "Read-in INI box: "
                + "({:>8.3f}{:>8.3f}{:>8.3f})".format(*self.box.gbox)
                + "; "
                + "({:>8.3f}{:>8.3f}{:>8.3f})".format(*hbox)
                + "\n"
            )

    def _read_sxyz(self):
        # TODO: REFACTOR in new style:
        # TODO: object lists to replace arrays
        # TODO: reading template molecules for each species from separate files

        # atms_inp = []
        # atms_inp.append([])
        # axyz_inp = []
        # axyz_inp.append([] * 3)
        # atms_out = []
        # atms_out.append([])
        # axyz_out = []
        # axyz_out.append([] * 3)

        atms_inp = []
        atms_inp.append([])
        axyz_inp = []
        axyz_inp.append([] * 3)
        logger.info(
            f"Created atms_inp of {len(atms_inp)} item(s) & axyz_inp of "
            "{len(axyz_inp)} item(s) x {axyz_inp[len(axyz_inp) - 1]}\n"
        )

        read_mol_xyz(self.dfinp, self.rems_inp, atms_inp, axyz_inp)

    def _read_config(self):
        # MS: currently assumes entire CONFIG file contains a single template molecule
        # MS: molecule name either taken from user input (if provided) or given default name
        # TODO: REFACTOR to use after reading in FIELD file to separate out and name individual molecules

        fconf = ioconfig.CONFIGFile(self.dfinp)
        mol_name = (
            tuple(self.options.molecule.names)
            if len(self.options.molecule.names) > 0
            else ("MOLECULE")
        )

        # rescale positions to nm according to user input (default 0.1 for angstroms in DL_POLY, user selects for DL_MESO/DPD)

        fconf.readInMols(
            self.rems_inp,
            self.mols_in,
            self.box.gbox,
            mol_name,
            self.options.shape.ldpd,
        )

    def _read_field(self):
        # MS: reads DL_MESO FIELD file to find template molecule
        # MS: currently rejects DL_POLY FIELD files as these can only be used with a CONFIG file
        # TODO: REFACTOR to use contents of either type of FIELD file with a CONFIG file (see above)

        ffld = iofield.FIELDFile(self.dfinp)

        # rescale positions to nm according to user input
        ffld.readInMols(
            self.rems_inp,
            self.mols_in,
            self.box.gbox,
            tuple(self.options.molecule.names),
            self.options.shape.ldpd,
        )

    def _read_spdb(self):
        fpdb = iopdb.pdbFile(self.dfinp)

        fpdb.readInMols(
            self.rems_inp,
            self.mols_in,
            self.box.gbox,
            tuple(self.options.molecule.names),
            tuple(self.options.molecule.molids),
            lenscale=0.1
        )
        # AB: Now the coords are rescaled upon reading from PDB file
        # AB: no further rescaling is necessary!

        # MS: automatically rescales positions and box size from angstroms to nm
        #     (removes restriction to only use PDB files for bilayers)

        # if ishape != 8:  # AB: any better solution?
        #    options.shape.dmin *= 10.0
        #    rmin *= 10.0

        #     for mols in mols_in:
        #         for mol in mols:
        #             for atm in mol.items:
        #                 atm.setRvec(atm.getRvec()*0.1)
        #     if isinstance(box.gbox, list) and len(box.gbox) > 2:
        #         box.gbox[0] *= 0.1
        #         box.gbox[1] *= 0.1
        #         box.gbox[2] *= 0.1
        #         box.cbox = np.array(box.gbox)
        #         options.shape.inpbox = True
        #         if not options.shape.inpbox:
        #             box.gbox[0] = 0.0
        #             box.gbox[1] = 0.0
        #             box.gbox[2] = 0.0

    def read_input(self, box: Box) -> List[MoleculeSet]:
        self.box = box
        if self.options.input.file[-4:] == SGRO:
            self._read_sgro()
        elif self.options.input.file[-4:] == SXYZ:
            self._read_sxyz()
        elif (
            self.options.input.file[:6] == CONFIG_BASE
            or self.options.input.file[-4:] == SDLP
            or self.options.input.file[-4:] == SDLM
        ):
            self._read_config()
        elif self.options.input.file[:5] == FIELD_BASE:
            self._read_field()
        elif self.options.input.file[-4:] == SPDB:
            self._read_spdb()
        else:
            logger.error(
                f"Unrecongnised input format: '{self.options.input.file}"
                f"' [no extension => DL_POLY/DL_MESO CONFIG]\n"
            )
            raise RuntimeError

        return self.mols_in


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
            if self.options.shape.type.is_bilayer:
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


class Generator:
    def __init__(self, options: Options):
        self.writer_handler = WriterHandler(options)
        self.reader_handler = ReaderHandler(options)
        self.box = Box([], [])
        self.options = options
        self.cbox = None
        self.mols_out: List[MoleculeSet] = []
        self.mols_in: List[MoleculeSet] = []
        logger.info(
            f"Created {self.mols_out} - empty (output) list of species\n"
        )

        if not options.shape.type.is_smiles:
            for i in range(options.molecule.npick):
                self.mols_out.append(
                    MoleculeSet(
                        i, 0, sname=options.molecule.names[i], stype="output"
                    )
                )
                logger.info(
                    f"Added {self.mols_out[i]} to the output list of species\n"
                )

    def __guess_bonds(self) -> None:
        raise NotImplementedError
        ##### - Figuring out bonding connections within molecule(s) - experimental!
        logger.info(
            "\n*** Topology guessing based on .gro file (experimental) - START ***"
        )
        #
        self.mols_in[0][0].assignBonds()
        self.mols_in[0][0].guessBondsFromDistances()
        self.mols_in[0][0].guessBondsFromAtomNames()
        #
        logger.info(
            "\n*** Topology guessing based on .gro file (experimental) - END ***\n"
        )
        ##### - Figuring out bonding connections within molecule(s) - DONE

    def order_species(self):
        ##### - Ordering species - START
        # AB: making sure the order of species is as specified in the input
        slen = -1
        if self.options.output.ext == SPDB:
            slen = 4

        mols_inp = []
        for i in range(len(self.options.molecule.names)):
            for j in range(len(self.mols_in)):
                if slen == 4:
                    if (
                        (self.options.molecule.names[i])[:slen]
                        == (self.mols_in[j][0].getName())[:slen]
                    ):
                        mols_inp.append(self.mols_in[j])
                        mols_inp[-1].indx = i
                        break
                elif (
                    self.options.molecule.names[i]
                    == self.mols_in[j][0].getName()
                ):
                    mols_inp.append(self.mols_in[j])
                    mols_inp[-1].indx = i
                    break
        if len(self.mols_in) != len(mols_inp):
            raise RuntimeError(
                "\n Numbers of read-in and expected distinct molecules (species) differ"
            )

        logger.debug(f"Read-in {self.mols_in}")

        self.mols_in = mols_inp
        ##### - Ordering species - DONE

        logger.debug(f"Ordered {mols_inp}")

        if len(self.mols_in) > 0:
            logger.info(
                f"Read-in M_mols = {len(self.mols_in)}, "
                f"Mol_Names = {[mol.name for mol in self.mols_in[:]]}, "
                f"N_mols = {[len(molset) for molset in self.mols_in]}, "
                f"N_atms = {[len(molset[0]) for molset in self.mols_in]}, "
                f"M_atms = {sum(len(mols) for molset in self.mols_in for mols in molset)}\n"
            )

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
        read_mol_xyz(dfinp, self.reader_handler.rems_inp, atms_inp, axyz_inp)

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
            f"\nTotal # mols = {mmols}  with # atoms = {len(mols_in[0][0].items)} "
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
                            .items[self.options.molecule.mext]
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
    ) -> None:
        sfx = "nmr"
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

        else:
            raise RuntimeError(
                f"Unexpected combination of shape {self.options.shape.type} "
                f"and fill {self.options.shape.fill}"
            )

        sub = "_" + str(self.options.shape.type)  # + '_'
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
            subr = "_" + str(self.options.shape.type) + "_cr"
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

        sub = "_" + str(self.options.shape.type)  # + '_'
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
            subr = "_" + str(self.options.shape.type) + "_cr"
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
        sub = "_" + str(self.options.shape.type)  # +'_'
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
            ishape=self.options.shape.type.ishape,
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

    def _backbone_director(self, options: Options, mols_in: List[MoleculeSet]):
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
        if options.shape.type.is_backboned:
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

    def _generate_from_molset(
        self,
        ovec: Union[Vec3, None] = None,
    ) -> None:
        """Changes the state of mols_out"""

        ##### - Backbone directors - START
        self._backbone_director(self.options, self.mols_in)
        ##### - Backbone directors - DONE

        ##### - Shape generation - START
        if ovec is None:
            ovec = Vec3()

        if self.options.shape.type.is_waves:
            self._gen_waves(self.mols_in, self.mols_out)

        elif self.options.shape.type.is_vesicle:
            self._gen_vesicle(
                self.mols_in, self.mols_out, self.options.shape.cavr, ovec
            )

        elif self.options.shape.type.is_ball:
            self._gen_ball(
                self.mols_in, self.mols_out, self.options.shape.cavr, ovec
            )

        elif self.options.shape.type.is_rod:
            self._gen_rod(
                self.mols_in, self.mols_out, self.options.shape.cavr, ovec
            )

        elif self.options.shape.type.is_bilayer:
            self._gen_bilayer(self.mols_in, self.mols_out)

        elif self.options.shape.type.is_lattice:
            self._gen_lattice(self.mols_in, self.mols_out, ovec)

        elif self.options.shape.type.is_ring:
            self._gen_ring(
                self.mols_in, self.mols_out, self.options.shape.cavr, ovec
            )

        else:
            logger.warning(
                f"The shape {self.options.shape.type} is unknown to the generator"
            )

        logger.info(
            f"\nTotal number of molecules = {sum(len(mols) for mols in self.mols_out)}\n"
        )
        logger.info(
            f"Molecule distribution = {[len(mols) for mols in self.mols_out]}\n"
        )

        ##### - Structure placement - START
        if not self.options.shape.type.is_lattice:
            placer = StructurePlacer(self.mols_out, self.box, self.options)
            placer.place()
        ##### - Structure placement - DONE

        return self.mols_out

    def read_input(self):
        self.mols_in = self.reader_handler.read_input(self.box)

    def generate_smiles(self):
        """Modifies mols_out"""
        if not self.options.input.smiles:
            logger.error("Can't generate smiles with non-smiles input")
        # SMILES style input for molecules to be generated from scratch
        smiles = []
        snames = []
        rems_inp = []

        fsml = smlFile(self.options.input.full_path)
        fsml.readInSmiles(
            rems_inp,
            smiles,
            snames,
            self.box.gbox,
            self.options.molecule.names,
            self.options.molecule.molids,
        )  # , verbose=True)

        # if options.output.ext == SGRO:
        #    rscale = 0.1  # angstrom -> nm

        if len(self.options.molecule.dbkinks) > 0:
            logger.info(
                f"Will generate molecules from scratch with SMILES: {smiles} "
                f"with double bond 'kinks' for atoms {self.options.molecule.dbkinks}\n"
            )
        else:
            logger.info(
                f"Will generate molecules from scratch with SMILES: {smiles} "
                f"without double bond 'kinks'\n"
            )

        for i in range(len(smiles)):
            smile = ""
            if isinstance(smiles[i], list):
                # AB: in case of more than one SMILES string
                for j in range(len(smiles[i])):
                    # AB: in case of more than one isomer(s) with the same chemical formula
                    smile = smiles[i][j][0]
                    smlnm = smiles[i][j][1]
                    chemf = smiles[i][j][2]

                    if (
                        j == 0
                    ):  # create only one MoleculeSet per chemical formula
                        self.mols_out.append(
                            MoleculeSet(i, 0, sname=smlnm, stype="output")
                        )
                        logger.debug(
                            f"Added {self.mols_out[i]} to the output list of species"
                        )

                    logger.debug(
                        f"\nCalling  Smiles().getMolecule('{smile}', '{smlnm}') ...\n"
                    )
                    self.mols_out[i].addItem(
                        Smiles(smile=smile, name=smlnm).getMolecule(
                            smile=smile,
                            aname=smlnm[:5],
                            sdkinks=self.options.molecule.dbkinks,
                            putHatoms=True,
                            withTopology=False,  # True,
                            alignZ=self.options.shape.alignz,
                            verbose=False,
                        )
                    )
                    logger.debug(
                        f"\n Added new molecule {i} based on SMILES '{smile}' \n"
                        f" {self.mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(self.mols_out[i][-1])} ...\n"
                    )
                    # self.mols_out[i][-1].refresh() #updateRvecs()
                    # print(f"\n{sname}::main(): Refreshed molecule {i} based on SMILES '{smile}' \n"
                    #      f" {self.mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(self.mols_out[i][-1])} ...\n")
                    # sys.exit(0)
            else:
                # AB: in case of only one SMILES string (seems to be deprecated)
                smile = smiles[i][0]
                smlnm = smiles[i][1]
                chemf = smiles[i][2]

                self.mols_out.append(
                    MoleculeSet(0, 0, sname=smlnm, stype="output")
                )
                logger.info(
                    f"Added {self.mols_out[i]} to the output list of species"
                )

                logger.debug(
                    f"\n Calling  Smiles().getMolecule('{smile}', '{smlnm}') ...\n"
                )
                self.mols_out[i].addItem(
                    Smiles(smile=smile, name=smlnm).getMolecule(
                        smile=smile,
                        aname=smlnm[:5],
                        sdkinks=self.options.molecule.dbkinks,
                        putHatoms=True,
                        verbose=False,
                    )
                )
                logger.debug(
                    f"\n Added new molecule {i} based on SMILES '{smile}' - \n"
                    f" name = '{self.mols_out[i][-1].name}', chemf = '{chemf}', natoms = {len(self.mols_out[i][-1])} ...\n"
                )
        placer = StructurePlacer(self.mols_out, self.box, self.options)
        placer.place()

    def generate_shape(self):
        if (
            self.options.shape.type.is_dens
            or self.options.shape.type.is_smiles
        ):
            logger.error("Wrong input to generate shape")
            return

        self.order_species()

        self._generate_from_molset()

    def generate_densities(self):
        if not self.options.shape.type.is_dens:
            logger.error("Wrong input to generate densities")
            return

        self.order_species()

        # and isinstance(options.shape.density_names, list) \
        # and len(options.shape.density_names) > 0:

        logger.debug(
            f"\nDensNames = {self.options.shape.density_names} - "
            f"doing density calcs ..."
        )

        rgrid = self.options.shape.dens_range

        molsys = MolecularSystem(
            sname="mols_inp",
            stype="input",
            molsets=self.mols_in,
            vbox=list(self.box.gbox[:3]),
        )

        mtot = molsys.getMass()
        isElemMass = molsys.setMassElems()
        if not isElemMass:
            logger.info(
                f"\nMolSys failed to reset mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )
        else:
            logger.info(
                f"\nMolSys resetting mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )

        # if options.input.file[-4:] == SGRO:
        # rcom, rcog = molsys.getRvecs(isupdate=True)
        rcom = molsys.items[0].getRcom(isupdate=True)
        rcog = molsys.items[0].getRcog(isupdate=True)
        logger.debug(f"\nMolSys(inp) initial Rcom[0] = {rcom}")
        logger.debug(f"MolSys(inp) initial Rcog[0] = {rcog}")

        rcom, rcog = molsys.getRvecs(isupdate=True)
        logger.debug(f"\nMolSys(inp) initial Rcom[:] = {rcom}")
        logger.debug(f"MolSys(inp) initial Rcog[:] = {rcog}")

        # AB: center the system at the origin
        # bmin, bmax = molsys.getDims()
        # bbox = np.array(bmax) - np.array(bmin)
        # borg = (np.array(bmax) + np.array(bmin))*0.5
        # rcob = Vec3(*borg)

        # box.cbox = bbox.copy()
        # box0 = box.cbox.copy()
        hbox = Vec3(*self.box.gbox) * 0.5

        molsys.moveBy(-hbox)

        rcom = molsys.items[0].getRcom(isupdate=True)
        rcog = molsys.items[0].getRcog(isupdate=True)
        logger.debug(f"\nMolSys(inp) initial Rcom[0] = {rcom}")
        logger.debug(f"MolSys(inp) initial Rcog[0] = {rcog}")

        rcom, rcog = molsys.getRvecs(isupdate=True)
        logger.debug(f"\nMolSys(inp) initial Rcom[:] = {rcom}")
        logger.debug(f"MolSys(inp) initial Rcog[:] = {rcog}")

        if self.options.molecule.names[-1] == "TIP3":
            rcom_pbc = Vec3()
            rcog_pbc = Vec3()
            mass_mset = 0.0
            for im, molset in enumerate(molsys.items[:-1]):
                # AB: testing / debugging
                # rcom_mset = Vec3()
                # rcog_mset = Vec3()
                # for mol in molset:
                #     rcom_mol, rcog_mol = mol.getRvecs(isupdate=True, box=box.cbox)
                #     rcom_mset += rcom_mol * mol.getMass()
                #     rcog_mset += rcog_mol
                # rcom_mset /= molset.getMass()
                # rcog_mset /= float(len(molset.items))

                rcom0, rcog0 = molset.items[0].getRvecs(
                    isupdate=True, box=self.box.cbox, isMolPBC=True
                )
                rcom_mset = rcom0.copy() * molset.items[0].getMass()
                rcog_mset = rcog0.copy()
                for mol in molset[1:]:
                    rcom, rcog = mol.getRvecs(
                        isupdate=True, box=self.box.cbox, isMolPBC=True
                    )
                    rvec = rcom0 + pbc(rcom - rcom0, self.box.cbox)
                    rcom0 = rcom.copy()
                    mol.moveBy(rvec - rcom)
                    rcom_mset += rcom * mol.getMass()
                    rcog_mset += rcog
                rcom_mset /= molset.getMass()
                rcog_mset /= float(len(molset.items))

                # rcom_mset, rcog_mset = molset.getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
                logger.debug(
                    f"\nMolSet *PBC* Rcom[{im}] = {rcom_mset} "
                    f"for {molset.name} of {molset.getMass()} m.a.u.- initial"
                )
                logger.debug(
                    f"MolSet *PBC* Rcog[{im}] = {rcog_mset} "
                    f"for {molset.name} of {molset.nitems} atoms  - initial"
                )

                mass_mset += molset.getMass()
                rcom_pbc += rcom_mset * molset.getMass()
                rcog_pbc += rcog_mset
            rcom_pbc /= mass_mset
            rcog_pbc /= float(len(molsys.items[:-1]))
            logger.debug(f"\nMolSet *PBC* Rcom[:] = {rcom_pbc} - initial")
            logger.debug(f"MolSet *PBC* Rcog[:] = {rcog_pbc} - initial")
        else:
            rcom_pbc, rcog_pbc = molsys.getRvecs(
                isupdate=True, box=self.box.cbox
            )  # , isMolPBC=True)
            logger.debug(f"\nMolSys *PBC* Rcom = {rcom_pbc} - initial")
            logger.debug(f"MolSys *PBC* Rcog = {rcog_pbc} - initial")

        # AB: just a test
        rpbc = molsys.getRcomPBC(self.box.cbox)
        logger.info(
            f"\nMolSys *PBC* Rcom = {rpbc} "
            f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(self.box.cbox)} "
        )
        rpbc = molsys.getRcogPBC(self.box.cbox)
        logger.info(
            f"MolSys *PBC* Rcog = {rpbc} "
            f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(self.box.cbox)} "
        )

        if self.options.shape.origin is ShapeOrigin.COB:
            org = hbox
        elif self.options.shape.origin is ShapeOrigin.COM:
            org = rcom_pbc
        else:
            org = rcog_pbc

        molsys.moveBy(-org)
        org = Vec3()

        # AB: just a test
        rpbc = molsys.getRcomPBC(self.box.cbox)
        logger.info(
            f"\nMolSys *PBC* Rcom = {rpbc} "
            f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(self.box.cbox)} "
        )
        rpbc = molsys.getRcogPBC(self.box.cbox)
        logger.info(
            f"MolSys *PBC* Rcog = {rpbc} "
            f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(self.box.cbox)} "
        )

        if self.options.molecule.names[-1] == "TIP3":
            rcom_pbc = Vec3()
            rcog_pbc = Vec3()
            mass_mset = 0.0
            for im, molset in enumerate(molsys.items[1:]):
                rcom_mset, rcog_mset = molset.getRvecs(
                    isupdate=True, box=self.box.cbox, isMolPBC=True
                )
                logger.debug(
                    f"\nMolSet *PBC* Rcom[{im}] = {rcom_mset} "
                    f"for {molset.name} of {molset.getMass()} m.a.u.- final"
                )
                logger.debug(
                    f"MolSet *PBC* Rcog[{im}] = {rcog_mset} "
                    f"for {molset.name} of {molset.nitems} atoms - final"
                )
                mass_mset += molset.getMass()
                rcom_pbc += rcom_mset * molset.getMass()
                rcog_pbc += rcog_mset
            rcom_pbc /= mass_mset
            rcog_pbc /= float(len(molsys.items))
            logger.info(f"\nMolSet *PBC* R'com[:] = {rcom_pbc} - final")
            logger.info(f"MolSet *PBC* R'cog[:] = {rcog_pbc} - final")
        else:
            rcom_pbc, rcog_pbc = molsys.getRvecs(
                isupdate=True, box=self.box.cbox, isMolPBC=True
            )
            logger.info(f"\nMolSys *PBC* R'com = {rcom_pbc} - final")
            logger.info(f"MolSys *PBC* R'cog = {rcog_pbc} - final")

        # AB: just a test
        rpbc = molsys.getRcomPBC(self.box.cbox)
        print(f"\nMolSys *PBC* Rcom = {rpbc} - total")
        rpbc = molsys.getRcogPBC(self.box.cbox)
        print(f"MolSys *PBC* Rcog = {rpbc} - total")

        inpName = self.options.input.file[:-4]
        sframe = ""
        if "frame" in inpName:
            iframe = inpName.find("frame")
            sframe = "_" + inpName[iframe:]
            inpName = inpName[:iframe]

        fsfx = (
            "Rc"
            + str(rgrid[0])
            + "-"
            + str(rgrid[1])
            + "-"
            + str(rgrid[2])
            + "nm_"
            + self.options.shape.origin.name.lower()
        )
        if "msys" in self.options.shape.density_names:
            inpName += fsfx + "_msys" + sframe
            self.options.shape.density_names.remove("msys")
            molsys.radialDensities(
                rorg=org,
                rmin=rgrid[1],
                rmax=rgrid[0],
                dbin=rgrid[2],
                clist=self.options.molecule.names,
                dlist=self.options.shape.density_names,
                bname=inpName,
            )
            # bname=options.input.file[:-4]+fsfx+'_msys')
        if "mset" in self.options.shape.density_names:
            inpName += fsfx + "_mset_"  # +molset.name+sframe
            self.options.shape.density_names.remove("mset")
            for molset in molsys.items:
                inpNameSet = inpName + molset.name + sframe
                molsys.radialDensities(
                    rorg=org,
                    rmin=rgrid[1],
                    rmax=rgrid[0],
                    dbin=rgrid[2],
                    clist=self.options.molecule.names,
                    dlist=self.options.shape.density_names,
                    bname=inpNameSet,
                )
                # bname=options.input.file[:-4]+fsfx+'_mset_'+molset.name)

        self.mols_out = molsys.items
        self.writer_handler.dfout.replace(".gro", "_PBCmols.gro")

    def dump_file(self):
        self.writer_handler.write_output(self.mols_out, self.box)
