# Box

### *class* pylimer_tools_cpp.Box(\*args, \*\*kwargs)

Bases: `pybind11_object`

Periodic simulation box supporting orthorhombic, LAMMPS triclinic,
and general 3D parallelepiped cell matrices with exact Voronoi
minimum-image periodic boundary conditions.

Overloaded function.

1. \_\_init_\_(self: pylimer_tools_cpp.Box, lx: typing.SupportsFloat | typing.SupportsIndex, ly: typing.SupportsFloat | typing.SupportsIndex, lz: typing.SupportsFloat | typing.SupportsIndex) -> None
2. \_\_init_\_(self: pylimer_tools_cpp.Box, x_lo: typing.SupportsFloat | typing.SupportsIndex, x_hi: typing.SupportsFloat | typing.SupportsIndex, y_lo: typing.SupportsFloat | typing.SupportsIndex, y_hi: typing.SupportsFloat | typing.SupportsIndex, z_lo: typing.SupportsFloat | typing.SupportsIndex, z_hi: typing.SupportsFloat | typing.SupportsIndex) -> None
3. \_\_init_\_(self: pylimer_tools_cpp.Box, x_lo: typing.SupportsFloat | typing.SupportsIndex, x_hi: typing.SupportsFloat | typing.SupportsIndex, y_lo: typing.SupportsFloat | typing.SupportsIndex, y_hi: typing.SupportsFloat | typing.SupportsIndex, z_lo: typing.SupportsFloat | typing.SupportsIndex, z_hi: typing.SupportsFloat | typing.SupportsIndex, xy: typing.SupportsFloat | typing.SupportsIndex, xz: typing.SupportsFloat | typing.SupportsIndex, yz: typing.SupportsFloat | typing.SupportsIndex) -> None
4. \_\_init_\_(self: pylimer_tools_cpp.Box, cell_matrix: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[3, 3]”], origin: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[3, 1]”] = array([0., 0., 0.])) -> None

### Methods Summary

| [`adjust_positions_to`](#pylimer_tools_cpp.Box.adjust_positions_to)(self, positions, new_box)     | Affinely map flattened 3N point positions from this box to new_box.                                                                                                                                                         |
|----------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [`adjust_vectors_to`](#pylimer_tools_cpp.Box.adjust_vectors_to)(self, vectors, new_box)         | Linearly map flattened 3N displacement/offset vectors from this box to new_box.                                                                                                                                             |
| [`apply_deformation_gradient`](#pylimer_tools_cpp.Box.apply_deformation_gradient)(self, F)               | Deform this box in-place by a 3x3 deformation gradient F (det(F) > 0).                                                                                                                                                      |
| [`apply_pbc`](#pylimer_tools_cpp.Box.apply_pbc)(self, distances)                        | Apply periodic boundary conditions (PBC): wrap distances into the Voronoi minimum-image cell.                                                                                                                               |
| [`apply_simple_shear`](#pylimer_tools_cpp.Box.apply_simple_shear)(\*args, \*\*kwargs)            | Overloaded function.                                                                                                                                                                                                        |
| [`deformed_by`](#pylimer_tools_cpp.Box.deformed_by)(self, F)                              | Return a new Box deformed by the 3x3 deformation gradient F (det(F) > 0).                                                                                                                                                   |
| [`from_cell_matrix`](#pylimer_tools_cpp.Box.from_cell_matrix)(cell_matrix[, origin])           | Construct a Box from a 3x3 column-major cell matrix H = [a, b, c] and an optional origin.                                                                                                                                   |
| [`from_fractional`](#pylimer_tools_cpp.Box.from_fractional)(self, frac)                       | Convert fractional box coordinates to a Cartesian point r0 + H \* s.                                                                                                                                                        |
| [`from_lattice_vectors`](#pylimer_tools_cpp.Box.from_lattice_vectors)(a, b, c[, origin])           | Construct a Box from three lattice vectors a, b, c and an optional origin.                                                                                                                                                  |
| [`get_bounding_box`](#pylimer_tools_cpp.Box.get_bounding_box)(self)                            | Get an orthogonal box that encloses all 8 corners of this box.                                                                                                                                                              |
| [`get_cell_matrix`](#pylimer_tools_cpp.Box.get_cell_matrix)(self)                             | Get the 3x3 cell matrix H = [a, b, c].                                                                                                                                                                                      |
| [`get_deformation_gradient_to`](#pylimer_tools_cpp.Box.get_deformation_gradient_to)(self, new_box)        | Compute the 3x3 deformation gradient F = H_new @ H_old^{-1} mapping this box to new_box.                                                                                                                                    |
| [`get_edge_lengths`](#pylimer_tools_cpp.Box.get_edge_lengths)(self)                            | Get Euclidean norms [||a||, ||b||, ||c||] of the three lattice vectors.                                                                                                                                                     |
| [`get_high_x`](#pylimer_tools_cpp.Box.get_high_x)(self)                                  | Get the upper bound of the box in x direction.                                                                                                                                                                              |
| [`get_high_y`](#pylimer_tools_cpp.Box.get_high_y)(self)                                  | Get the upper bound of the box in y direction.                                                                                                                                                                              |
| [`get_high_z`](#pylimer_tools_cpp.Box.get_high_z)(self)                                  | Get the upper bound of the box in z direction.                                                                                                                                                                              |
| [`get_image_offset`](#pylimer_tools_cpp.Box.get_image_offset)(self, nx, ny, nz)                | Compute periodic lattice displacement H \* [nx, ny, nz].                                                                                                                                                                    |
| [`get_inverse_cell_matrix`](#pylimer_tools_cpp.Box.get_inverse_cell_matrix)(self)                     | Get the inverse 3x3 cell matrix H^{-1}.                                                                                                                                                                                     |
| [`get_l`](#pylimer_tools_cpp.Box.get_l)(self)                                       | Get the three characteristic lengths of the box in an array/list.                                                                                                                                                           |
| [`get_lammps_tilt_reduced_box`](#pylimer_tools_cpp.Box.get_lammps_tilt_reduced_box)(self)                 | Return a lattice-equivalent LAMMPS triclinic Box with reduced tilts (<br/><br/>```<br/>|xy|<br/>```<br/><br/> <= Lx/2, <br/><br/>```<br/>|xz|<br/>```<br/><br/> <= Lx/2, <br/><br/>```<br/>|yz|<br/>```<br/><br/> <= Ly/2). |
| [`get_lattice_vector`](#pylimer_tools_cpp.Box.get_lattice_vector)(self, i)                       | Get lattice vector i (0, 1, or 2) as a 3D vector.                                                                                                                                                                           |
| [`get_low_x`](#pylimer_tools_cpp.Box.get_low_x)(self)                                   | Get the lower bound of the box in x direction.                                                                                                                                                                              |
| [`get_low_y`](#pylimer_tools_cpp.Box.get_low_y)(self)                                   | Get the lower bound of the box in y direction.                                                                                                                                                                              |
| [`get_low_z`](#pylimer_tools_cpp.Box.get_low_z)(self)                                   | Get the lower bound of the box in z direction.                                                                                                                                                                              |
| [`get_lx`](#pylimer_tools_cpp.Box.get_lx)(self)                                      | Get the length of the box in x direction.                                                                                                                                                                                   |
| [`get_ly`](#pylimer_tools_cpp.Box.get_ly)(self)                                      | Get the length of the box in y direction.                                                                                                                                                                                   |
| [`get_lz`](#pylimer_tools_cpp.Box.get_lz)(self)                                      | Get the length of the box in z direction.                                                                                                                                                                                   |
| [`get_min_perpendicular_thickness`](#pylimer_tools_cpp.Box.get_min_perpendicular_thickness)(self)             | Get minimum perpendicular thickness of the LLL/Minkowski-reduced cell.                                                                                                                                                      |
| [`get_offset`](#pylimer_tools_cpp.Box.get_offset)(self, distances)                       | Compute the offset required to compensate for periodic boundary conditions.                                                                                                                                                 |
| [`get_origin`](#pylimer_tools_cpp.Box.get_origin)(self)                                  | Get the origin vector r0 of the box.                                                                                                                                                                                        |
| [`get_perpendicular_thicknesses`](#pylimer_tools_cpp.Box.get_perpendicular_thicknesses)(self)               | Get perpendicular thicknesses between opposite parallel faces of H.                                                                                                                                                         |
| [`get_reduced_cell_matrix`](#pylimer_tools_cpp.Box.get_reduced_cell_matrix)(self)                     | Get the LLL/Minkowski-reduced 3x3 lattice basis matrix.                                                                                                                                                                     |
| [`get_shear_direction`](#pylimer_tools_cpp.Box.get_shear_direction)(self)                         | Get legacy single-axis cyclic shear direction (0, 1, or 2), or -1 otherwise.                                                                                                                                                |
| [`get_shear_magnitude`](#pylimer_tools_cpp.Box.get_shear_magnitude)(self)                         | Get legacy single-axis cyclic simple shear magnitude, or 0.0 otherwise.                                                                                                                                                     |
| [`get_tilt_xy`](#pylimer_tools_cpp.Box.get_tilt_xy)(self)                                 | Get the xy triclinic tilt entry H[0, 1].                                                                                                                                                                                    |
| [`get_tilt_xz`](#pylimer_tools_cpp.Box.get_tilt_xz)(self)                                 | Get the xz triclinic tilt entry H[0, 2].                                                                                                                                                                                    |
| [`get_tilt_yz`](#pylimer_tools_cpp.Box.get_tilt_yz)(self)                                 | Get the yz triclinic tilt entry H[1, 2].                                                                                                                                                                                    |
| [`get_volume`](#pylimer_tools_cpp.Box.get_volume)(self)                                  | Compute the volume of the box.                                                                                                                                                                                              |
| [`interpolate`](#pylimer_tools_cpp.Box.interpolate)(self, other, f)                       | Interpolate smoothly (with linear volume evolution) between this box and another box.                                                                                                                                       |
| [`is_lammps_triclinic`](#pylimer_tools_cpp.Box.is_lammps_triclinic)(self)                         | Check whether the cell matrix is upper-triangular with positive diagonal (LAMMPS convention).                                                                                                                               |
| [`is_orthogonal`](#pylimer_tools_cpp.Box.is_orthogonal)(self)                               | Check whether the box is purely orthorhombic (zero off-diagonal entries).                                                                                                                                                   |
| [`is_sheared`](#pylimer_tools_cpp.Box.is_sheared)(self)                                  | Check whether the box is non-orthogonal (sheared or triclinic).                                                                                                                                                             |
| [`is_triclinic`](#pylimer_tools_cpp.Box.is_triclinic)(self)                                | Check whether the box has non-zero off-diagonal triclinic entries.                                                                                                                                                          |
| [`is_valid_offset`](#pylimer_tools_cpp.Box.is_valid_offset)(self, potential_offset[, ...])    | Check whether the passed offset is a valid lattice offset in this box.                                                                                                                                                      |
| [`simple_shear_deformation_gradient`](#pylimer_tools_cpp.Box.simple_shear_deformation_gradient)(...[, plane])   | Build the 3x3 deformation gradient F = I + gamma \* e_disp \* e_grad^T for simple shear.                                                                                                                                    |
| [`to_fractional`](#pylimer_tools_cpp.Box.to_fractional)(self, point)                        | Convert a Cartesian point to fractional box coordinates H^{-1} (r - r0).                                                                                                                                                    |
| [`with_simple_shear`](#pylimer_tools_cpp.Box.with_simple_shear)(self, shear_magnitude[, plane]) | Return a new Box obtained by composing simple shear onto this box.                                                                                                                                                          |

### Methods Documentation

#### adjust_positions_to(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), positions: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], new_box: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Affinely map flattened 3N point positions from this box to new_box.

* **Parameters:**
  * **positions** – Flattened 3N point positions
  * **new_box** – Target Box
* **Returns:**
  Affinely transformed positions

#### adjust_vectors_to(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), vectors: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], new_box: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Linearly map flattened 3N displacement/offset vectors from this box to new_box.

* **Parameters:**
  * **vectors** – Flattened 3N displacement or offset vectors
  * **new_box** – Target Box
* **Returns:**
  Linearly transformed vectors

#### apply_deformation_gradient(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), F: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 3]']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Deform this box in-place by a 3x3 deformation gradient F (det(F) > 0).

Updates H -> F @ H and origin -> F @ origin.

* **Parameters:**
  **F** – 3x3 deformation gradient matrix with positive determinant

#### apply_pbc(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), distances: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Apply periodic boundary conditions (PBC): wrap distances into the Voronoi minimum-image cell.

* **Parameters:**
  **distances** – The distances to adjust
* **Returns:**
  The adjusted distances

#### apply_simple_shear(\*args, \*\*kwargs)

Overloaded function.

1. apply_simple_shear(self: pylimer_tools_cpp.Box, shear_magnitude: typing.SupportsFloat | typing.SupportsIndex, shear_direction: typing.SupportsInt | typing.SupportsIndex = 0) -> None
   > Apply a simple shear to the box.

   > For shear magnitude, you specify the shear strain $\gamma$.
   > * **param shear_magnitude:**
   >   The shear magnitude ($\gamma$)
   > * **param shear_direction:**
   >   Direction of shear: 0 for xy, 1 for yz, 2 for zx.
   >   Use any other integer to disable shear.
2. apply_simple_shear(self: pylimer_tools_cpp.Box, shear_magnitude: typing.SupportsFloat | typing.SupportsIndex, plane: pylimer_tools_cpp.ShearPlane) -> None
   > Apply a simple shear to the box along a specified ShearPlane.
   > * **param shear_magnitude:**
   >   The shear magnitude ($\gamma$)
   > * **param plane:**
   >   Shear plane enum value

#### deformed_by(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), F: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 3]']) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Return a new Box deformed by the 3x3 deformation gradient F (det(F) > 0).

* **Parameters:**
  **F** – 3x3 deformation gradient matrix with positive determinant
* **Returns:**
  Deformed Box

#### *static* from_cell_matrix(cell_matrix: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 3]'], origin: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]'] = array([0., 0., 0.])) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Construct a Box from a 3x3 column-major cell matrix H = [a, b, c]
and an optional origin.

* **Parameters:**
  * **cell_matrix** – Right-handed 3x3 cell matrix with positive determinant
  * **origin** – Box origin vector (default: [0, 0, 0])
* **Returns:**
  Constructed Box

#### from_fractional(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), frac: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Convert fractional box coordinates to a Cartesian point r0 + H \* s.

#### *static* from_lattice_vectors(a: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]'], b: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]'], c: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]'], origin: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]'] = array([0., 0., 0.])) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Construct a Box from three lattice vectors a, b, c and an optional origin.

* **Parameters:**
  * **a** – First lattice vector
  * **b** – Second lattice vector
  * **c** – Third lattice vector
  * **origin** – Box origin vector (default: [0, 0, 0])
* **Returns:**
  Constructed Box

#### get_bounding_box(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Get an orthogonal box that encloses all 8 corners of this box.

For orthogonal boxes, the resulting box is identical to the current box.

* **Returns:**
  A new Box object representing the bounding box

#### get_cell_matrix(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Get the 3x3 cell matrix H = [a, b, c].

#### get_deformation_gradient_to(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), new_box: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Compute the 3x3 deformation gradient F = H_new @ H_old^{-1} mapping this box to new_box.

* **Parameters:**
  **new_box** – Target Box
* **Returns:**
  3x3 deformation gradient matrix F

#### get_edge_lengths(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Get Euclidean norms [||a||, ||b||, ||c||] of the three lattice vectors.

#### get_high_x(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the upper bound of the box in x direction.

* **Returns:**
  The upper x-coordinate boundary

#### get_high_y(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the upper bound of the box in y direction.

* **Returns:**
  The upper y-coordinate boundary

#### get_high_z(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the upper bound of the box in z direction.

* **Returns:**
  The upper z-coordinate boundary

#### get_image_offset(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), nx: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), ny: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), nz: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Compute periodic lattice displacement H \* [nx, ny, nz].

#### get_inverse_cell_matrix(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Get the inverse 3x3 cell matrix H^{-1}.

#### get_l(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Get the three characteristic lengths of the box in an array/list.

* **Returns:**
  Array containing [Lx, Ly, Lz] box dimensions

#### get_lammps_tilt_reduced_box(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Return a lattice-equivalent LAMMPS triclinic Box with reduced tilts
(

```
|xy|
```

 <= Lx/2, 

```
|xz|
```

 <= Lx/2, 

```
|yz|
```

 <= Ly/2).

* **Returns:**
  Tilt-reduced Box

#### get_lattice_vector(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), i: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Get lattice vector i (0, 1, or 2) as a 3D vector.

#### get_low_x(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the lower bound of the box in x direction.

* **Returns:**
  The lower x-coordinate boundary

#### get_low_y(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the lower bound of the box in y direction.

* **Returns:**
  The lower y-coordinate boundary

#### get_low_z(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the lower bound of the box in z direction.

* **Returns:**
  The lower z-coordinate boundary

#### get_lx(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the length of the box in x direction.

* **Returns:**
  The x-dimension length of the box

#### get_ly(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the length of the box in y direction.

* **Returns:**
  The y-dimension length of the box

#### get_lz(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the length of the box in z direction.

* **Returns:**
  The z-dimension length of the box

#### get_min_perpendicular_thickness(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get minimum perpendicular thickness of the LLL/Minkowski-reduced cell.

#### get_offset(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), distances: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Compute the offset required to compensate for periodic boundary conditions.

Useful e.g. if you are using absolute coordinates for distances, but
still need an infinite network,
e.g., if the bonds need to be able to get longer than half the box.

* **Parameters:**
  **distances** – The distances to compute offset for
* **Returns:**
  The computed offset

#### get_origin(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Get the origin vector r0 of the box.

#### get_perpendicular_thicknesses(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Get perpendicular thicknesses between opposite parallel faces of H.

#### get_reduced_cell_matrix(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Get the LLL/Minkowski-reduced 3x3 lattice basis matrix.

#### get_shear_direction(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get legacy single-axis cyclic shear direction (0, 1, or 2), or -1 otherwise.

#### get_shear_magnitude(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get legacy single-axis cyclic simple shear magnitude, or 0.0 otherwise.

#### get_tilt_xy(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the xy triclinic tilt entry H[0, 1].

#### get_tilt_xz(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the xz triclinic tilt entry H[0, 2].

#### get_tilt_yz(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the yz triclinic tilt entry H[1, 2].

#### get_volume(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the volume of the box.

$V = \det(H)$

* **Returns:**
  The volume of the box

#### interpolate(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), other: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), f: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Interpolate smoothly (with linear volume evolution) between this box and another box.

* **Parameters:**
  * **other** – Target Box
  * **f** – Interpolation factor in [0, 1]
* **Returns:**
  Interpolated Box

#### is_lammps_triclinic(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the cell matrix is upper-triangular with positive diagonal (LAMMPS convention).

#### is_orthogonal(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the box is purely orthorhombic (zero off-diagonal entries).

#### is_sheared(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the box is non-orthogonal (sheared or triclinic).

#### is_triclinic(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the box has non-zero off-diagonal triclinic entries.

#### is_valid_offset(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), potential_offset: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], abs_precision: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1e-05) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the passed offset is a valid lattice offset in this box.

* **Parameters:**
  * **potential_offset** – The offset to validate
  * **abs_precision** – Absolute precision for the validation
* **Returns:**
  True if the offset is valid, False otherwise

#### *static* simple_shear_deformation_gradient(shear_magnitude: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), plane: [pylimer_tools_cpp.ShearPlane](pylimer_tools_cpp.ShearPlane.html.md#pylimer_tools_cpp.ShearPlane) = ShearPlane.XY) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Build the 3x3 deformation gradient F = I + gamma \* e_disp \* e_grad^T
for simple shear.

* **Parameters:**
  * **shear_magnitude** – Engineering shear strain gamma
  * **plane** – Shear plane (default: ShearPlane.XY)
* **Returns:**
  3x3 deformation gradient matrix F

#### to_fractional(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), point: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[3, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']

Convert a Cartesian point to fractional box coordinates H^{-1} (r - r0).

#### with_simple_shear(self: [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box), shear_magnitude: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), plane: [pylimer_tools_cpp.ShearPlane](pylimer_tools_cpp.ShearPlane.html.md#pylimer_tools_cpp.ShearPlane) = ShearPlane.XY) → [pylimer_tools_cpp.Box](#pylimer_tools_cpp.Box)

Return a new Box obtained by composing simple shear onto this box.

* **Parameters:**
  * **shear_magnitude** – Shear strain gamma
  * **plane** – Shear plane (default: ShearPlane.XY)
* **Returns:**
  Sheared Box
