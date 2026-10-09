import logging
from typing import Any

from typeguard import typechecked

from shapes.basics.defaults import Defaults
from shapes.project.base import BaseCollection, BaseItem
from shapes.project.composition import Composition
from shapes.project.species import Components

logger = logging.getLogger("__main__")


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


class Lamella(BaseItem):
    """A lamella of two leaflets, sharing one composition or holding one each."""

    @typechecked
    def __init__(
        self,
        components: Components,
        rmin: float | None = None,
        shell_thickness: float = 0.0,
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
            lamella needs one. Set it with a shell on every lamella, or on the first alone
            without a shell, to have the generator scale the leaflet radii.
        shell_thickness : float, default=0.0
            Distance from *rmin* to the outer end of the outer leaflet's bones, from which
            the outer leaflet's rmin is worked out at generation. 0.0 leaves the outer
            leaflet's rmin unset, for the generator to scale.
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
        self.shell_thickness = shell_thickness
        self.inner_leaflet_dmin = inner_leaflet_dmin
        self.outer_leaflet_dmin = outer_leaflet_dmin
        if inner_leaflet_composition is None:
            inner_leaflet_composition = Composition(components)
        if outer_leaflet_composition is None:
            outer_leaflet_composition = Composition(components)
        self.inner_leaflet_composition = inner_leaflet_composition
        self.outer_leaflet_composition = outer_leaflet_composition
        self.symmetric = symmetric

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

        The first layer of an empty collection takes the default dmin and rmin. Any
        other leaves them unset, to be scaled from the layer before.

        Parameters
        ----------
        value : int | None, default=None
            Number of layers to add. None adds one.
        """
        amount = 1 if value is None else value
        for _ in range(amount):
            first = len(self) == 0
            self.append(
                Layer(
                    self._components,
                    dmin=Defaults.Shape.DMIN if first else None,
                    rmin=Defaults.Shape.RMIN if first else None,
                    name=f"lr_{len(self)}",
                )
            )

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

        The first lamella of an empty collection takes the default rmin and the default
        dmin for its inner leaflet. Everything else is left unset, to be scaled.

        Parameters
        ----------
        value : int | None, default=None
            Number of lamellae to add. None adds one.
        """
        amount = 1 if value is None else value
        for _ in range(amount):
            first = len(self) == 0
            self.append(
                Lamella(
                    self._components,
                    rmin=Defaults.Shape.RMIN if first else None,
                    inner_leaflet_dmin=Defaults.Shape.DMIN if first else None,
                    name=f"lr_{len(self)}",
                )
            )

    @property
    def _attr_param_map(self) -> dict[str, str]:
        attrs = super()._attr_param_map
        attrs["_components"] = "components"
        return attrs
