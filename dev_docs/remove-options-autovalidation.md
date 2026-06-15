# Plan: Remove autovalidation machinery from `shapes/basics/options.py`

## Goal

Remove the `ValidatedAttrs` / `Validator` / `Listener` auto-validation cascade
(and GUI listeners) from [`shapes/basics/options.py`](../shapes/basics/options.py).
Keep the **per-property** validation inside each setter (e.g. `rmin` clamping,
`fill` rejecting incompatible spherical fills). Cross-attribute consistency is
established **once at assembly** by the consumers that assign options in
dependency order: `InputParser.parseCLI`, `OptionsSerDes.deserialize`, and the
`project` package.

## Why

The original design auto-validated dependent attributes on every `__setattr__`
so a GUI could change one option and have dependents re-validate live. That GUI
hook is no longer used: the `project` package now translates its declarative
state into `_options` once, on assembly. The cascade is therefore dead weight
that adds a hidden control-flow layer, silent error registration, and a fragile
dependency graph.

## Dependency map (what the cascade actually did)

Re-running a dependent setter with its *current* value accomplished exactly
these effects. This is the behavior that must be preserved by ordering /
explicit re-assignment once the cascade is gone:

| Prime changed | Dependent re-run | Effect that matters |
|---|---|---|
| `stype` | `dmin` | waves -> resets **scalar** dmin to 0.7 (skipped if value is a list!) |
| `stype` / `fill` / `dmin` / `layers` | `rmin` | clamp rmin >= dmin (FIBO) / >= 0.5*dmin (RINGS*) |
| `stype` | `fill` | reject incompatible fill for spherical shapes |
| `stype`, `layers.{quantity,*_scaling}` | `layers` | reconcile quantity vs stype (ves/bilayer/monolayer -> >=2; non-applicable -> 1) and vs `len(dmin/rmin/nmols)` |
| `stype`, `resnames` | `molids` | non-lattice must have names or ids |
| `layers` | `fracs` | `len(fracs) <= layers.quantity` + recompute norm/cumulative |

## Steps

### 1. Remove the machinery (`options.py`)
- Delete classes `Listener`, `ValidatedAttrs`, `Validator`.
- Drop the base from `Layers`, `ShapeOptions`, `MoleculeOptions` (-> plain
  classes) and from `ShapeType` (-> `class ShapeType(Enum)`); remove their
  `super().__init__()` calls.
- Delete all `self._notify_updated_attributes(...)` calls inside setters (keep
  the direct cross-setter writes like `self.rmin = new_rmin`).
- In `Options.__init__`: delete `val = Validator()`, all 16 `set_dependency(...)`,
  and `self.validator = val`.
- Delete `Options.attributes_are_valid`.

### 2. `OptionsSerDes.deserialize` — order fixes
- Move the `fill` assignment up to immediately after `stype`, giving order
  `resnames -> molids -> ... -> stype -> fill -> dmin -> rmin -> nmols -> layers -> fracs`,
  so `rmin` clamps against the deserialized fill (was clamping against the
  default; previously repaired by the `fill->rmin` cascade).
- Fix `opts.molecule.ids = ...` -> `opts.molecule.molids = ...` (there is no
  `ids` property; it was writing a dead attribute and `molids` kept its default).
- `layers` is already assigned after stype/dmin/rmin/nmols and `fracs` after it —
  unchanged.

### 3. `InputParser.parseCLI` — reorder + targeted reconciliation
- Reorder the `if`-blocks into dependency order:
  `stype -> fill -> dmin -> rmin (incl. rcut) -> nmols -> lring -> layers
  -> resnames -> molids -> ... -> fracs`.
  Fixes the two ordering bugs: `layers` was before `nmols`, `molids` before
  `resnames`. (`turns`, paths, angles, flags are order-independent and stay.)
- Add targeted reconciliation for the **omitted-flag** gaps the cascade covered:
  - after the `stype` block: `options.shape.dmin = options.shape.dmin`
    (scalar self-assign -> waves->0.7 reset when `--dmin` omitted; safe for
    multi-layer lists, only touches `_dmin[0]`).
  - after the `nmols`/`lring` blocks: `options.shape.layers = options.shape.layers`
    unconditionally (so vesicle/bilayer/monolayer quantity-forcing runs even
    when `--layers` is omitted).

### 4. `project` package — set `layers` as a whole value
[`structure.py`](../shapes/project/structure.py) `_to_options` currently
mutates sub-fields (`layers.quantity = ...`, `layers.rmin_scaling = ...`,
`layers.dmin_scaling = ...`), which only worked via the
`quantity/*_scaling -> layers` cascade and assigned dmin/rmin *after* layers.
- Reorder so `dmin`/`rmin` are set first, then assign `layers` as a single value
  so the setter reconciles once against the now-set stype/dmin/rmin:
  ```python
  self._options.shape.dmin = dmins or self.dmin
  self._options.shape.rmin = rmins or self.rmin
  self._options.shape.layers = [len(self.layers),
                                self.layers.dmin_scaling,
                                self.layers.rmin_scaling]
  self._options.molecule.fracs = fracs
  ```
- Apply the same pattern to every `_to_options` override that touches layers.

### 5. Listeners / validity guard
- `scripts/shape.py`, `scripts/densities.py`, `scripts/smiles.py`: remove
  `LogListener()` + `add_listener` calls and the `LogListener` import.
- `shapes/basics/utils.py`: delete `LogListener` and drop `Listener` from its
  import; remove the `if not options.attributes_are_valid:` guard in
  `Generator.__init__`. Bad values now raise at assignment time and are already
  caught by the existing `try/except` around `parseCLI` and `Generator(...)` in
  `shape.py`.

### 6. `ShapeType`
- `class ShapeType(Enum)`; delete its `__init__` (it only initialized
  `ValidatedAttrs` state). All `is_*` properties, `__eq__`, `__hash__`,
  `__str__`, `ishape` are independent and remain. Removing the custom
  `__setattr__` makes member construction a clean plain Enum.

### 7. Docstrings
- Rewrite the module header and affected class docstrings: drop all mention of
  auto-validation, `Validator`, `Listener`, `ValidatedAttrs`, GUI live-updates,
  and the "validated" framing. New synopsis: plain option containers with
  per-property validation; cross-attribute consistency established once at
  assembly in dependency order.

### 8. Tests
[`tests/shapes_unit_tests/basics/test_options.py`](../tests/shapes_unit_tests/basics/test_options.py):
- Delete `DummyVA`, `TestValidatedAttrs`, and the `ValidatedAttrs` / `Validator`
  imports.
- Drop the `listener` fixture, `add_listener` use, and every
  `listener.update.assert_*`. The value assertions in `TestShapeOptions` stay
  and still cover the kept per-property logic.
