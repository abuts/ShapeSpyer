import contextlib
import logging
from typing import Any

from typeguard import typechecked

from shapes.basics.defaults import Defaults
from shapes.project.base import BaseCollection, BaseItem
from shapes.project.composition import Composition
from shapes.project.species import Components

logger = logging.getLogger("__main__")


def _next_item_name(existing_names: tuple[str, ...], start: int, prefix: str = "lr_") -> str:
    """Return the first ``<prefix><index>`` name not already in *existing_names*."""
    taken = set(existing_names)
    idx = start
    while (candidate := f"{prefix}{idx}") in taken:
        idx += 1
    return candidate


class Layer(BaseItem):
    """A layer of spherical structures."""

    @typechecked
    def __init__(
        self,
        components: Components,
        composition: Composition | None = None,
        dmin: float | None = None,
        rmin: float | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the layer over the structure components.

        Parameters
        ----------
        components : Components
            The structure components.
        composition : Composition | None, default=None
            How much of each component the layer holds. None takes a new composition
            over *components*.
        dmin : float | None, default=None
            Minimum distance between 'bone' atoms in the layer. The first layer needs
            one; None in every later layer scales it from layer to layer instead.
        rmin : float | None, default=None
            Radius of the internal cavity in the centre of the layer. The first layer
            needs one; None in every later layer scales it from layer to layer instead.
        **kwargs : Any
            Passed on to the parent initializer.

        Raises
        ------
        ValueError
            If *composition* has no entry for one of *components*.
        """
        super().__init__(**kwargs)
        self.components = components
        if composition is None:
            composition = Composition(components)
        else:
            for component in components:
                if component not in composition:
                    err_msg = (
                        f"The composition given to {self.name} has no entry for "
                        f"{component.name}"
                    )
                    raise ValueError(err_msg)
        self.composition = composition
        self.dmin = dmin
        self.rmin = rmin

    def __str__(self) -> str:
        """Return the layer's name, spacing and composition.

        Returns
        -------
        str
            ``Layer name: dmin=..., rmin=..., composition=...``.
        """
        return (
            f"Layer {self.name}: dmin={self.dmin}, rmin={self.rmin}, "
            f"composition={self.composition}"
        )

    def __repr__(self) -> str:
        """Custom representation of the object."""
        return str(self)

    @property
    def thickness(self) -> float | None:
        """How far the layer reaches out from its rmin: its longest molecule, in nm.

        The molecules point outward, so the layer is one molecule long, wherever their
        ``mint`` and ``mext`` atoms sit.

        Returns
        -------
        float | None
            The composition's ``max_molecule_length``, or None if no component the layer
            places has one.
        """
        return self.composition.max_molecule_length


class Lamella(BaseItem):
    """A lamella of two leaflets, sharing one composition or holding one each."""

    # The shell of a lamella made before its molecules are known: the outer leaflet then
    # starts half of it, 1.2 nm, past rmin
    DEFAULT_SHELL_THICKNESS: float = 2.4

    @typechecked
    def __init__(
        self,
        components: Components,
        rmin: float | None = None,
        shell_thickness: float | None = None,
        inner_leaflet_dmin: float | None = None,
        outer_leaflet_dmin: float | None = None,
        inner_leaflet_composition: Composition | None = None,
        outer_leaflet_composition: Composition | None = None,
        *,
        symmetric: bool = True,
        **kwargs: Any,
    ) -> None:
        """Initialize the lamella's two leaflets over the structure components.

        Parameters
        ----------
        components : Components
            The structure components.
        rmin : float | None, default=None
            Radius of the internal cavity, where the inner leaflet starts. The first
            lamella needs one; None on every later lamella has the generator scale their
            leaflets from the first one.
        shell_thickness : float | None, default=None
            Distance from *rmin* to the outer end of the outer leaflet, see
            ``shell_thickness``. None works it out once, from the leaflets as they are
            now: the inner leaflet's longest molecule, the outer leaflet's dmin and the
            outer leaflet's longest molecule, rounded to 2 decimals; without them,
            ``DEFAULT_SHELL_THICKNESS``.
        inner_leaflet_dmin : float | None, default=None
            Minimum distance between 'bone' atoms in the inner leaflet. The first
            lamella needs one; None in every later leaflet scales it instead.
        outer_leaflet_dmin : float | None, default=None
            Minimum distance between 'bone' atoms in the outer leaflet. None in every
            leaflet after the first lamella's inner one scales it instead.
        inner_leaflet_composition : Composition | None, default=None
            How much of each component the inner leaflet holds. None takes a new
            composition over *components*.
        outer_leaflet_composition : Composition | None, default=None
            How much of each component the outer leaflet holds. None takes a new
            composition over *components*. Detached and dropped when *symmetric*.
        symmetric : bool, default=True
            Whether the leaflets share one composition, as set through ``symmetric``.
        **kwargs : Any
            Passed on to the parent initializer.

        Raises
        ------
        ValueError
            If a given composition has no entry for one of *components*.
        """
        super().__init__(**kwargs)
        for composition in (inner_leaflet_composition, outer_leaflet_composition):
            if composition is None:
                continue
            for component in components:
                if component not in composition:
                    err_msg = (
                        f"A composition given to {self.name} has no entry for "
                        f"{component.name}"
                    )
                    raise ValueError(err_msg)
        self.components = components
        self.rmin = rmin
        self.inner_leaflet_dmin = inner_leaflet_dmin
        self.outer_leaflet_dmin = outer_leaflet_dmin
        if inner_leaflet_composition is None:
            inner_leaflet_composition = Composition(components)
        if outer_leaflet_composition is None:
            outer_leaflet_composition = Composition(components)
        self.inner_leaflet_composition = inner_leaflet_composition
        self.outer_leaflet_composition = outer_leaflet_composition
        self.symmetric = symmetric
        if shell_thickness is None:
            inner_length = self.inner_leaflet_composition.max_molecule_length
            outer_length = self.outer_leaflet_composition.max_molecule_length
            if inner_length is None or outer_length is None or outer_leaflet_dmin is None:
                shell_thickness = self.DEFAULT_SHELL_THICKNESS
            else:
                shell_thickness = round(inner_length + outer_leaflet_dmin + outer_length, 2)
        self._shell_thickness = shell_thickness

    def __str__(self) -> str:
        """Return the lamella's geometry and each leaflet's composition.

        Returns
        -------
        str
            ``Lamella name: rmin=..., shell_thickness=... (``, then one indented line per
            leaflet, inner first: ``inner: dmin=..., composition=...``.
        """
        return (
            f"Lamella {self.name}: rmin={self.rmin}, "
            f"shell_thickness={self.shell_thickness} (\n"
            f"    inner: dmin={self.inner_leaflet_dmin}, "
            f"composition={self.inner_leaflet_composition};\n"
            f"    outer: dmin={self.outer_leaflet_dmin}, "
            f"composition={self.outer_leaflet_composition}\n"
            "  )"
        )

    def __repr__(self) -> str:
        """Custom representation of the object."""
        return str(self)

    @property
    def shell_thickness(self) -> float:
        """Distance from rmin to the outer end of the outer leaflet, in nm.

        Worked out once when the lamella is made, or set. It stays as it is when the
        components or the compositions change; the outer leaflet's start,
        ``outer_leaflet_rmin``, moves instead.

        Returns
        -------
        float
            The shell.
        """
        return self._shell_thickness

    @shell_thickness.setter
    def shell_thickness(self, value: float) -> None:
        """Set the shell, as it is: a thin one crowds the leaflets.

        Parameters
        ----------
        value : float
            Distance from rmin to the outer end of the outer leaflet, in nm.
        """
        self._shell_thickness = value

    @property
    def outer_leaflet_rmin(self) -> float | None:
        """Radius where the outer leaflet starts, in nm, as the generator gets it.

        The shell less the outer leaflet's longest molecule, past rmin, so that leaflet
        ends at ``rmin + shell_thickness``; half the shell past rmin while no outer
        component has a molecule length. A thin shell, or a longer molecule ticked after
        the shell was set, can bring it down to rmin or below, and the leaflets overlap;
        ``VesicleStructure`` refuses to generate only once it is under 1.6 times the outer
        leaflet dmin.

        Returns
        -------
        float | None
            The radius, or None while rmin is unset.
        """
        if self.rmin is None:
            return None
        outer_length = self.outer_leaflet_composition.max_molecule_length
        if outer_length is None:
            return self.rmin + self._shell_thickness / 2
        return self.rmin + self._shell_thickness - outer_length

    @property
    def _attr_param_map(self) -> dict[str, str]:
        """Attribute names mapped to their initializer parameter names.

        The shell lives behind a property, so it goes by its stored value.

        Returns
        -------
        dict[str, str]
            Each attribute to serialize mapped to the parameter name it goes by in the
            serialized output, the repr and the initializer call.
        """
        attrs = super()._attr_param_map
        attrs.pop("shell_thickness", None)
        attrs["_shell_thickness"] = "shell_thickness"
        return attrs

    @property
    def symmetric(self) -> bool:
        """Whether the two leaflets share one composition.

        Returns
        -------
        bool
            True if the outer leaflet holds the inner leaflet's composition itself.
        """
        return self.inner_leaflet_composition is self.outer_leaflet_composition

    @symmetric.setter
    @typechecked
    def symmetric(self, value: bool) -> None:
        """Make the leaflets share one composition, or give each its own.

        Sharing detaches the outer leaflet's own composition, which then no longer
        follows the components. Splitting gives the outer leaflet a copy of the shared
        one. Setting the current state changes nothing.

        Parameters
        ----------
        value : bool
            True to share the inner leaflet's composition, False to split it.
        """
        if value and not self.symmetric:
            self.outer_leaflet_composition.detach()
            self.outer_leaflet_composition = self.inner_leaflet_composition
        elif not value and self.symmetric:
            self.outer_leaflet_composition = self.inner_leaflet_composition.copy()

    def swap(self) -> None:
        """Exchange the inner and outer leaflet compositions.

        The dmins, ``rmin`` and ``shell_thickness`` stay as they are.
        """
        self.inner_leaflet_composition, self.outer_leaflet_composition = (
            self.outer_leaflet_composition,
            self.inner_leaflet_composition,
        )


class Layers(BaseCollection[Layer]):
    """A collection of layers for spherical structures."""

    # A first layer's spacing and radius: 15 molecules on its equator with a rings fill
    DEFAULT_DMIN: float = Defaults.Shape.DMIN
    DEFAULT_RMIN: float = 1.2

    @typechecked
    def __init__(
        self,
        components: Components,
        rmin_scaling: float = Defaults.Shape.LAYERS[2],
        dmin_scaling: float = Defaults.Shape.LAYERS[1],
        **kwargs: Any,
    ) -> None:
        """Initialize the collection over the structure components.

        Parameters
        ----------
        components : Components
            The structure components each new layer is built over.
        rmin_scaling : float, default=Defaults.Shape.LAYERS[2]
            Scaling of rmin from layer to layer, used when every layer after the first
            leaves its rmin unset.
        dmin_scaling : float, default=Defaults.Shape.LAYERS[1]
            Scaling of dmin from layer to layer, used when every layer after the first
            leaves its dmin unset.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self._components: Components = components
        self.rmin_scaling: float = rmin_scaling
        self.dmin_scaling: float = dmin_scaling

    @typechecked
    def add(self, value: int | None = None) -> None:
        """Add new layers, each over the structure components.

        The first layer of an empty collection takes ``DEFAULT_DMIN`` and
        ``DEFAULT_RMIN``. Any other takes the dmin of the layer before, and starts where
        the heads of the two layers are a dmin apart. The generator puts each ``mext``
        atom at rmin plus the longest bone of all components; a head reaches past it by
        its molecule's overhang, ``molecule_length`` less ``bone_length``. So the rmin is
        the rmin before, plus the longest bone, plus the largest overhang among the
        present components of the layer before, plus the largest among all components,
        whose heads the new layer turns back in, plus dmin, rounded to 2 decimals. While
        the rmin or dmin before is unknown, or no component has a molecule read, the rmin
        is left unset.

        Parameters
        ----------
        value : int | None, default=None
            Number of layers to add. None adds one.
        """
        amount = 1 if value is None else value
        for _ in range(amount):
            if len(self) == 0:
                dmin, rmin = self.DEFAULT_DMIN, self.DEFAULT_RMIN
            else:
                previous = self[-1]
                dmin, rmin = previous.dmin, None
                # Bone and overhang, the molecule past its bone, of each component read
                sizes = {}
                for component in self._components:
                    bone, length = component.bone_length, component.molecule_length
                    if bone is not None and length is not None:
                        sizes[component] = (bone, length - bone)
                placed = [
                    sizes[component]
                    for component, present, _ in previous.composition.items
                    if present and component in sizes
                ]
                if previous.rmin is not None and dmin is not None and sizes:
                    # The generator puts every Mext at rmin + the longest bone of all
                    # components; heads reach past it, out of the previous layer and
                    # into the new one, where every component starts ticked
                    longest_bone = max(bone for bone, _ in sizes.values())
                    previous_overhang = max((overhang for _, overhang in placed), default=0.0)
                    new_overhang = max(overhang for _, overhang in sizes.values())
                    rmin = round(
                        previous.rmin + longest_bone + previous_overhang + new_overhang + dmin, 2
                    )
            self.append(
                Layer(
                    self._components,
                    dmin=dmin,
                    rmin=rmin,
                    name=_next_item_name(self.names, len(self)),
                )
            )

    def __delitem__(self, idx: int | str) -> None:
        """Remove a layer and detach its composition observer."""
        removed = self[idx]
        super().__delitem__(idx)
        with contextlib.suppress(ValueError):
            removed.composition.detach()

    def __setitem__(self, idx: int | str, value: Layer) -> None:
        """Replace a layer and detach the replaced layer's composition observer."""
        replaced = self[idx]
        super().__setitem__(idx, value)
        if replaced is not value and replaced.composition is not value.composition:
            with contextlib.suppress(ValueError):
                replaced.composition.detach()

    @property
    def as_list(self) -> list[Layer]:
        """A property that provides a list of all layers in the collection.

        Returns
        -------
        list[Layer]
            the list of layers in the collection.
        """
        return self._items

    @property
    def _attr_param_map(self) -> dict[str, str]:
        attrs = super()._attr_param_map
        attrs["_components"] = "components"
        return attrs


class Lamellae(BaseCollection[Lamella]):
    """A collection of lamellae for spherical structures."""

    # A first lamella's inner leaflet spacing and radius: 15 molecules on its equator
    # with a rings fill
    DEFAULT_DMIN: float = Defaults.Shape.DMIN
    DEFAULT_RMIN: float = 1.2

    @typechecked
    def __init__(
        self,
        components: Components,
        rmin_scaling: float = Defaults.Shape.LAYERS[2],
        dmin_scaling: float = Defaults.Shape.LAYERS[1],
        **kwargs: Any,
    ) -> None:
        """Initialize the collection over the structure components.

        Parameters
        ----------
        components : Components
            The structure components each new lamella is built over.
        rmin_scaling : float, default=Defaults.Shape.LAYERS[2]
            Scaling of rmin from leaflet to leaflet, used when every lamella after the
            first leaves its rmin unset.
        dmin_scaling : float, default=Defaults.Shape.LAYERS[1]
            Scaling of dmin from leaflet to leaflet, used when every leaflet after the
            first lamella's inner one leaves its dmin unset.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self._components: Components = components
        self.rmin_scaling: float = rmin_scaling
        self.dmin_scaling: float = dmin_scaling

    @typechecked
    def add(self, value: int | None = None) -> None:
        """Add new lamellae, each over the structure components.

        The first lamella of an empty collection takes ``DEFAULT_RMIN``, and
        ``DEFAULT_DMIN`` for both leaflets. Any other takes the leaflet dmins of the
        lamella before, and starts where its inner leaflet's heads are an outer leaflet
        dmin from the heads of the outer leaflet before, as in ``Layers.add``: the outer
        leaflet rmin before, plus the longest bone of all components, plus the largest
        overhang among the present components of that outer leaflet, plus the largest
        among all components, plus the outer leaflet dmin, rounded to 2 decimals. With no
        molecule read, the reach is half the shell before, which gives its rmin plus
        shell plus outer leaflet dmin. While the rmin or outer leaflet dmin before is
        unknown, the rmin is left unset. Each new lamella works out its own shell from its
        leaflets.

        Parameters
        ----------
        value : int | None, default=None
            Number of lamellae to add. None adds one.
        """
        amount = 1 if value is None else value
        for _ in range(amount):
            if len(self) == 0:
                rmin, inner_dmin, outer_dmin = (
                    self.DEFAULT_RMIN,
                    self.DEFAULT_DMIN,
                    self.DEFAULT_DMIN,
                )
            else:
                previous = self[-1]
                inner_dmin, outer_dmin = previous.inner_leaflet_dmin, previous.outer_leaflet_dmin
                rmin = None
                # Bone and overhang, the molecule past its bone, of each component read
                sizes = {}
                for component in self._components:
                    bone, length = component.bone_length, component.molecule_length
                    if bone is not None and length is not None:
                        sizes[component] = (bone, length - bone)
                placed = [
                    sizes[component]
                    for component, present, _ in previous.outer_leaflet_composition.items
                    if present and component in sizes
                ]
                outer_rmin = previous.outer_leaflet_rmin
                if outer_rmin is not None and outer_dmin is not None:
                    if sizes:
                        # As in Layers.add: the previous outer leaflet's heads reach out,
                        # the new inner leaflet's heads reach in
                        longest_bone = max(bone for bone, _ in sizes.values())
                        previous_overhang = max((overhang for _, overhang in placed), default=0.0)
                        new_overhang = max(overhang for _, overhang in sizes.values())
                        reach = longest_bone + previous_overhang + new_overhang
                    else:
                        # No molecule lengths: the outer leaflet fills the shell's outer half
                        reach = previous.shell_thickness / 2
                    rmin = round(outer_rmin + reach + outer_dmin, 2)
            self.append(
                Lamella(
                    self._components,
                    rmin=rmin,
                    inner_leaflet_dmin=inner_dmin,
                    outer_leaflet_dmin=outer_dmin,
                    name=_next_item_name(self.names, len(self)),
                )
            )

    @staticmethod
    def _detach_lamella(lamella: Lamella) -> None:
        """Detach compositions owned by a removed lamella."""
        for comp in (lamella.inner_leaflet_composition, lamella.outer_leaflet_composition):
            with contextlib.suppress(ValueError):
                comp.detach()

    def __delitem__(self, idx: int | str) -> None:
        """Remove a lamella and detach its composition observers."""
        removed = self[idx]
        super().__delitem__(idx)
        self._detach_lamella(removed)

    def __setitem__(self, idx: int | str, value: Lamella) -> None:
        """Replace a lamella and detach the replaced lamella's composition observers."""
        replaced = self[idx]
        super().__setitem__(idx, value)
        if replaced is not value:
            self._detach_lamella(replaced)

    @property
    def _attr_param_map(self) -> dict[str, str]:
        attrs = super()._attr_param_map
        attrs["_components"] = "components"
        return attrs
