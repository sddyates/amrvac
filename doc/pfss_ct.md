# PFSS with constrained transport

[TOC]

# Introduction {#pfss-ct-intro}

The module `mod_pfss_ct` extrapolates the potential magnetic field of a global map
of the radial field, out to a source surface, as a vector potential on the cell
edges. With constrained transport (`typedivbfix='ct'`) the staggered field then has
no divergence, down to round-off, on any level of refinement. Without it the module
gives the field at cell centers. It needs 3D spherical coordinates, and works with
the mhd, mf and twofl physics.

It differs from `mod_pfss`: the longitude of the first column of the map and the
top degree are treated, every degree that the rows and columns of the map hold is
exact, no coefficient file is kept, and a map with a net flux is refused.

# The map {#pfss-ct-map}

A legacy ASCII vtk file of `STRUCTURED_POINTS`, as read for `boundary_data_file_name`:
the first axis is theta, the second phi, in radians, and a `SCALARS` named `Br`, `br`
or `b1` is the radial field in code units. theta covers 0 to pi either on nodes, with a row at each
pole, or on cell centers. phi covers the circle once, from any first value, with or
without a repeated meridian.

A map of n rows of cell centers holds degrees up to n-1, and one of n rows of nodes
up to n-2, and orders up to (nphi-1)/2. The coefficients come from the cosine or sine
series of each order in theta, integrated on twice as many rows.

# Usage {#pfss-ct-usage}

    usr_init_vector_potential => pfss_ct_vector_potential

in `usr_init`, and in the routine set to `usr_set_parameters`

    pfss_ct_rss  = 2.5d0      ! source surface
    pfss_ct_lmax = 0          ! highest degree, 0: all that the map holds
    call pfss_ct_init('map.vtk')

Degrees below round-off of the largest are dropped, which is reported
(`pfss_ct_lused`). The net flux of the map is printed, and the run stops if it is above
`pfss_ct_monopole_tol` times the unsigned flux (default 1.0d-10, which only a balanced
map passes), unless `pfss_ct_allow_monopole` is set: the term of degree 0 is then
dropped, with a warning.

In the routine set to `usr_init_one_grid`

    if(stagger_grid) then
      call b_from_vector_potential(ixGs^LL,ixI^L,ixO^L,block%ws,x)
      call mhd_face_to_center(ixO^L,block)
    else
      call pfss_ct_field(ixI^L,ixO^L,b,x)
    end if

On more than one level call `recalculateB` once the grids are made, so that the
fields of two levels agree at their boundary. AMRVAC does so unless
`usr_improve_initial_condition` is set, and then that routine has to.

See `tests/mhd/pfss_ct_3D`.
