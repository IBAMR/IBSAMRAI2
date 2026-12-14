# Glossary of SAMRAI terms

This page defines the terms and concepts of SAMRAI 2 that IBSAMRAI2's code
comments, documentation, and pull requests use, so that each concept has one
name. Most entries name the class or function whose documentation is the
reference.

- Use SAMRAI's terms. If SAMRAI already names a concept, do not introduce a
  new name for it. The word in bold is the one to write; other words an entry
  lists are also correct and may stay in existing text.
- Some words have two senses on this page, such as "priority" and
  "component". State which sense is meant if both could apply.
- For a concept that neither this page nor SAMRAI names, first describe it
  with existing SAMRAI words. If a name is needed, use the term from the
  numerical-methods literature, and define it where it is first used.
- A pull request may introduce a new term only if all three hold:
  1. no term on this page, in SAMRAI, or in the literature names the concept;
  2. the concept recurs: it appears in more than one file, in an interface,
     or in the documentation, so the name saves more words than it costs; and
  3. the term is defined once, in the class documentation where readers
     first meet it, and the same pull request adds it to this page.

  Otherwise describe the thing in plain words. The names of new classes,
  structs, and input keys follow the same rule: a name built from terms on
  this page or in SAMRAI needs no entry, and a name that adds a word of its own
  must meet all three conditions.
- Do not use the words in "Words to avoid" in the senses given there.
- Existing SAMRAI identifiers and quoted text stay as they are, even where
  this page prefers another word. Other text in merged code that this page
  would reject is fixed by a pull request that already changes that file and
  fits its purpose, or when the file is next edited. Wording alone never gets
  its own pull request.

## Index space and boxes

- <a id="index-space"></a>**index space**: The integer lattice of cell indices
  of one level, fixed by the level's ratio to level zero. Refining a box by a
  ratio `r` maps it into the index space of a level `r` times finer
  (`hier::Box::refine()`). Coarsening (`hier::Box::coarsen()`) maps it to the
  smallest box of coarse cells that covers it. Two levels with the same index
  space have the same grid spacing. Each centering has its own index space,
  derived from the cell index space (see box). In a multiblock hierarchy, each
  block has its own index space.

- <a id="index"></a>**index** and <a id="integer-vector"></a>**integer vector**
  (`hier::Index`, `hier::IntVector`): A cell index, and a vector of integers
  with one component per direction, as used for ratios, ghost cell widths, and
  shifts. The components of an index or an integer vector are its entries, one
  per direction. The index classes of the centerings derive from `hier::Index`.
  A bare "index" means a cell index; name any other kind, such as a patch data
  index or a depth index.

- <a id="box"></a>**box** (`hier::Box`): A logically rectangular set of indices,
  given by its lower and upper indices. The box of a patch, the boxes of a
  level, and ghost boxes are in cell index space for every centering. Each data
  class converts a cell box to its own index space
  (`pdat::NodeGeometry::toNodeBox()`, `pdat::SideGeometry::toSideBox()`, and
  similar functions). The boxes of array data and of overlaps are in that
  converted space.

- <a id="box-list"></a>**box list** and <a id="box-array"></a>**box array**
  (`hier::BoxList`, `hier::BoxArray`): A linked list of boxes and an array of
  boxes. Neither requires its boxes to be disjoint.

- <a id="intersection"></a>**intersection** and <a id="set-difference"></a>**set
  difference**: The intersection of two boxes (`hier::Box::operator*`) is a box,
  possibly empty. The set difference of a box list and a box
  (`hier::BoxList::removeIntersections()`) is the part of the list's boxes
  outside the box, stored as a box list.

- <a id="coalesce"></a>**coalesce** (`hier::BoxList::coalesceBoxes()`): Replace
  two boxes of a list by their union wherever the union is a box, until no pair
  can be merged. The order of the boxes in the list determines the result.
  Coalescing does not remove overlaps. `hier::BoxList::simplifyBoxes()` instead
  gives a canonical list of disjoint boxes.

- <a id="chop"></a>**chop**, <a id="cut-point"></a>**cut point**, and
  <a id="cut-factor"></a>**cut factor** (`hier::BoxUtilities::chopBoxes()`): To
  chop a box is to split it into smaller boxes along cell boundaries. A cut
  point is the index of the cell just above a cut. The chopped boxes must
  respect a minimum and a maximum size and the cut factor: the length of each
  box in each direction must be a multiple of the cut factor's component in that
  direction, so that a box whose corners lie on the coarse grid still does after
  chopping. A bad cut point is one that would break a constraint;
  `hier::BoxUtilities::findBadCutPoints()` finds those that would leave a box
  boundary too close to the boundary of the domain. SAMRAI also writes "cut" and
  "split" for chopping.

- <a id="search-tree"></a>**search tree** (`hier::BoxTree`): A data structure
  that finds the boxes of a box array that intersect a query box faster than
  checking every box. Its queries return indices into the box array
  (`hier::BoxTree::findOverlapIndices()`). Built with periodic shifts, it also
  finds the periodic images of the boxes, under the index of the original box.
  Name the class, or write "search tree". SAMRAI 2's schedule documentation
  calls it a "binary box tree"; SAMRAI 4's documentation calls it a search tree.
  The documentation of some data classes (`pdat::EdgeData`,
  `pdat::OuternodeData`) uses "spatial index" for the (i, ..., k) part of an
  array index.

- <a id="periodic-shift"></a>**periodic shift** and
  <a id="periodic-image"></a>**periodic image**: In a periodic direction, the
  periodic shift is the number of cells of a level across the bounding box of
  the physical domain; in other directions it is zero
  (`hier::GridGeometry::getPeriodicShift()`, which takes the level's ratio to
  level zero and with no argument gives the shift of level 0). The periodic
  image of a box or an index is that box or index translated, in each periodic
  direction independently, by an integer multiple of the periodic shift in that
  direction.

## Patches, levels, and hierarchies

- <a id="patch"></a>**patch** (`hier::Patch`): A box of cells on one level,
  together with the data defined on those cells. Each patch is assigned to one
  MPI process.

- <a id="patch-number"></a>**patch number** (`hier::Patch::getPatchNumber()`):
  The position of a patch in its level. The level reports the box and the MPI
  process of each patch by its number (`hier::PatchLevel::getBoxForPatch()`,
  `hier::PatchLevel::getMappingForPatch()`).

- <a id="mpi-process"></a>**MPI process**: One process of the MPI job. SAMRAI 2
  also calls it a processor, as in `hier::ProcessorMapping`, and its number a
  rank (`tbox::SAMRAI_MPI::getRank()`). "Processor" and "rank" are correct for
  the place a patch is assigned or data are sent; otherwise write "MPI process",
  or "process" where the meaning is clear. `tbox::SAMRAI_MPI::getNodes()`
  returns the number of processes, but do not write "node" for a process,
  because a node is also a location of data.

- <a id="owner"></a>**owner**: The MPI process that a patch is assigned to.
  SAMRAI says that a process owns its patches. For the patch whose value is used
  at a location that several patches store, see priority; do not call that patch
  the owner without saying so.

- <a id="local-patch"></a>**local patch**: A patch assigned to this MPI process.
  The patch level iterator (`hier::PatchLevel::Iterator`) visits only the local
  patches, following what SAMRAI calls the owner-computes rule: each process
  computes on the patches it owns. In SAMRAI 2, every process has the boxes,
  processor mapping, and periodic shifts of all patches of a level, but `Patch`
  objects and patch data only for its local patches. SAMRAI 4 distributes the
  boxes too.

- <a id="level"></a>**level** and <a id="level-number"></a>**level number**
  (`hier::PatchLevel`, `hier::PatchLevel::getLevelNumber()`): A level is a set
  of patches that share one index space. Its level number, usually `ln` in code,
  is its position in a patch hierarchy, and level 0 is the coarsest. Level
  `ln + 1` refines part of level `ln` by the refinement ratio. A level can also
  exist outside a hierarchy, as the temporary levels of a schedule do.

- <a id="ratio-to-level-zero"></a>**ratio to level zero**
  (`hier::PatchLevel::getRatio()`): The ratio of the index space of a level to
  that of level 0, for each direction. It fixes the grid spacing and the
  periodic shift of the level. A negative component `-c` means that the level is
  `c` times coarser than level 0 in that direction, as for the temporary coarse
  levels of a schedule.

- <a id="refinement-ratio"></a>**refinement ratio**
  (`hier::PatchLevel::getRatioToCoarserLevel()`): The ratio of the index space
  of a level to that of the next coarser level, given for each direction. It is
  zero for level 0 and for a level outside a hierarchy. The input key
  `ratio_to_coarser` of `mesh::GriddingAlgorithm` is a database with one
  `level_n` entry for each level finer than level 0.

- <a id="patch-hierarchy"></a>**patch hierarchy** (`hier::PatchHierarchy`): The
  levels of a locally refined structured grid, which share one grid geometry and
  one patch descriptor. Level 0 is the coarsest. The composite grid is the
  finest cells of the hierarchy at each location.

- <a id="box-configuration"></a>**box configuration** and
  <a id="processor-mapping"></a>**processor mapping**
  (`hier::PatchLevel::getBoxes()`, `hier::ProcessorMapping`): The boxes of the
  patches of a level, and the MPI process that each patch is assigned to.

- <a id="grid-geometry"></a>**grid geometry** and
  <a id="patch-geometry"></a>**patch geometry** (`hier::GridGeometry`,
  `hier::PatchGeometry`): The grid geometry describes the physical domain and
  its periodic directions, and computes the boundary boxes of each patch.
  `xfer::Geometry` adds the refine and coarsen operators registered with it, and
  `geom::CartesianGridGeometry` adds the physical coordinates and the grid
  spacing. The patch geometry describes one patch: its ratio to level zero, its
  boundary boxes, and which physical boundaries it touches.

- <a id="physical-domain"></a>**physical domain**
  (`hier::GridGeometry::getPhysicalDomain()`): The union of a list of boxes in
  the index space of level 0. It may consist of several boxes. A point is
  outside the physical domain if it lies outside every one of these boxes.

- <a id="physical-boundary"></a>**physical boundary**,
  <a id="regular-boundary"></a>**regular boundary**, and
  <a id="periodic-boundary"></a>**periodic boundary**: The physical boundary is
  the boundary of the physical domain. A regular boundary is a non-periodic part
  of it, where boundary conditions set the ghost values
  (`hier::PatchGeometry::getTouchesRegularBoundary()`). A periodic boundary is a
  part in a periodic direction, where ghost values come from periodic images.
  SAMRAI function names such as `setPhysicalBoundaryConditions()` and
  `intersectsPhysicalBoundary()` use "physical boundary" for the regular
  boundary only.

- <a id="boundary-box"></a>**boundary box** (`hier::BoundaryBox`): A box of
  cells just outside a patch, one cell wide normal to the face, edge, or node of
  the patch that it touches, and extended along the boundary by the largest
  ghost cell width of the patch descriptor. Its codimension
  (`getBoundaryType()`) is 1 for a face (an edge in two spatial dimensions), 2
  for an edge in three spatial dimensions or a node in two, and 3 for a node in
  three spatial dimensions. The boundary boxes of a patch geometry lie at
  regular boundaries, outside the physical domain; `hier::CoarseFineBoundary`
  makes the same kind of box along a coarse-fine boundary.

- <a id="boundary-fill-box"></a>**boundary fill box**
  (`hier::PatchGeometry::getBoundaryFillBox()`): The ghost cells near one
  boundary box that a physical boundary fill sets: the boundary box intersected
  with the box of the patch grown by the ghost cell width to fill, then grown
  outward to that width normal to the boundary. It can reach past the boundary
  box, which is one cell wide, and it is empty if the width normal to the
  boundary is zero. A physical boundary fill is the setting of values outside
  the physical domain by `setPhysicalBoundaryConditions()`. A bare "fill box"
  means the fill box of a refine schedule.

- <a id="location-index"></a>**location index**
  (`hier::BoundaryBox::getLocationIndex()`): The number of the face, edge, or
  node of a patch that a boundary box lies on. For codimension 1, location index
  `2 d` is the lower boundary and `2 d + 1` the upper boundary in direction `d`.
  Use SAMRAI's numbering for any index over the sides of a patch.

- <a id="coarse-fine-boundary"></a>**coarse-fine boundary**
  (`hier::CoarseFineBoundary`): The boundary boxes of a fine level along its
  coarse-fine interface: the ghost cells just outside the interface, in the
  index space of the fine level. The coarse-fine interface is the part of the
  boundary of a fine level that is not shared with another patch of the same
  level or a periodic image of one, and does not lie on a non-periodic part of
  the physical boundary. It can lie on a periodic part of the physical boundary.
  Level 0 has no coarse-fine interface.

## Variables and patch data

- <a id="variable"></a>**variable** (`hier::Variable`): A description of a
  quantity: its name, a unique instance number, and the patch data factory that
  creates its storage. The concrete subclass, such as `pdat::CellVariable` or
  `pdat::SideVariable`, fixes its centering, data type, and depth. A variable
  holds no values. Its default patch data factory has a ghost cell width of
  zero; the ghost cell width of each patch data index is set when the index is
  registered.

- <a id="variable-context"></a>**variable context** (`hier::VariableContext`): A
  label that distinguishes data for the same variable, such as current, new, and
  scratch data.

- <a id="patch-descriptor"></a>**patch descriptor** (`hier::PatchDescriptor`):
  The table of patch data factories, held by the variable database
  (`hier::VariableDatabase::getPatchDescriptor()`) and shared by every patch of
  every hierarchy. It assigns the patch data indices
  (`definePatchDataComponent()`).

- <a id="patch-data-index"></a>**patch data index**: The integer that identifies
  one patch data component in the patch descriptor, and so the same patch data
  on every patch. The variable database maps each variable and context to one
  index and fixes its ghost cell width
  (`hier::VariableDatabase::registerVariableAndContext()`).
  `registerPatchDataIndex()` and `registerClonedPatchDataIndex()` make further
  indices for a variable, with no context. SAMRAI also calls a patch data index
  a component, as in a component selector (`hier::ComponentSelector`), a set of
  patch data indices used to allocate or deallocate data on a level. Do not
  confuse this with a depth component.

- <a id="patch-data"></a>**patch data** and
  <a id="patch-data-factory"></a>**patch data factory** (`hier::PatchData`,
  `hier::PatchDataFactory`): Patch data is the storage for one patch data index
  on one patch. The factory creates it. Every process has the factory for every
  patch data index, so it can compute box geometries for patches that are not
  local.

- <a id="interior"></a>**interior** (`hier::PatchData::getBox()`): The box of a
  patch, as opposed to its ghost region. For node, side, face, and edge data,
  the values on the patch boundary are interior values (`hier::BoxGeometry`).

- <a id="centering"></a>**centering**: The location of data values relative to a
  cell: cell, side, face, edge, or node. Name the centering by the SAMRAI data
  class, as in "side data". Index data has no centering of its own: its objects
  sit at cell indices, and its box geometry decides its overlaps.

- <a id="array-data"></a>**array data** (`pdat::ArrayData`): The array of values
  over one box, with a depth, in which cell, node, side, face, edge, and outer
  data store their values. Its box is in the index space of the data's
  centering.

- <a id="cell-data"></a>**cell data** (`pdat::CellData`): Values at cell
  centers, stored in one array.

- <a id="node-data"></a>**node data** (`pdat::NodeData`): Values at cell
  vertices, stored in one array.

- <a id="node"></a>**node**: In SAMRAI, most often a cell vertex, where node
  data have values. SAMRAI also uses "node" for a node of a tree or a graph
  (`hier::BoxTreeNode`, `mesh::AsyncBergerRigoutsosNode`, `hier::LayerNode`),
  and `tbox::SAMRAI_MPI::getNodes()` returns the number of MPI processes. Write
  "node" for a cell vertex, or for a node of a tree or graph that the sentence
  names; for a process, see MPI process.

- <a id="staggered-data"></a>**staggered data**: Side, face, and edge data:
  centerings that store one array per axis. The term comes from the literature;
  SAMRAI does not use it.

- <a id="side-data"></a>**side data** and <a id="face-data"></a>**face data**
  (`pdat::SideData`, `pdat::FaceData`): Two centerings with the same locations,
  the centers of cell sides, which are also called cell faces. Both store one
  array per axis. The array for axis `d` contains the values on the sides normal
  to direction `d`, and has one more index in direction `d` than the box of the
  patch. They differ in how the indices of each array are ordered:
  - Side data use the order of the cell index space, so every array is indexed
    `(i, j, k)`, like cell data. A `pdat::SideIndex` has the components of the
    cell index it is built from, plus one in the axis direction for the upper
    side.
  - Face data permute the indices of each array cyclically, so that the normal
    direction comes first and varies fastest in memory. In three spatial
    dimensions, the array for axis 1 is indexed `(j, k, i)`. A
    `pdat::FaceIndex` stores its components in the same permuted order.

  Side data may have arrays for only some axes
  (`pdat::SideData::getDirectionVector()`); face data always have an array for
  every axis. The two are separate patch data types, each with its own index
  class and outer data (`pdat::OutersideData`, `pdat::OuterfaceData`). Call
  each by its own name. "Cell faces" and "cell sides" still name the geometry.

- <a id="edge-data"></a>**edge data** (`pdat::EdgeData`): Values on cell edges,
  stored in one array per axis. The array for axis `d` contains the values on
  the edges parallel to direction `d`. In two spatial dimensions, the edges are
  cell sides: the array for axis 0 contains the values on the sides normal to
  direction 1.

- <a id="index-data"></a>**index data** (`pdat::IndexData`): Sparse patch data:
  at most one object of a user-defined type at each cell index of the ghost box,
  and nothing at the others. The objects are found through a table of pointers
  with one entry per cell. The box geometry template parameter, such as
  `pdat::CellGeometry`, decides only the overlaps used to copy and communicate
  the objects. The type must supply its own copying, packing, unpacking, and
  restart methods (`source/patchdata/index/README`). Iteration follows a list of
  the objects, whose order depends on the function that added each one. Index
  data has no array data and no depth, and it has no values on the patch
  boundary (`pdat::IndexVariable::dataLivesOnPatchBorder()` returns false).

- <a id="index-class"></a>**index class**: The class that indexes the values of
  a centering: `pdat::CellIndex`, `NodeIndex`, `SideIndex`, `FaceIndex`, or
  `EdgeIndex`. Outer data use the index class of their centering. The
  user-defined type of index data is not an index class.

- <a id="outer-data"></a>**outer data** (`pdat::OuterfaceData`,
  `pdat::OuternodeData`, `pdat::OutersideData`, `pdat::OuteredgeData`): Data
  stored only on the boundary of the box of a patch, in separate arrays for the
  lower and upper sides of the box. SAMRAI uses outer data where only the values
  on the patch boundary are needed, such as the flux sums at a coarse-fine
  interface in `algs::HyperbolicLevelIntegrator`.

- <a id="axis"></a>**axis**: For side, face, and edge data, the coordinate
  direction that selects one of the arrays: the normal direction for side and
  face data, and the tangent direction for edge data (`getAxis()` of
  `pdat::SideIndex`, `pdat::FaceIndex`, and `pdat::EdgeIndex`). The side and
  face data functions call the axis the normal (`side_normal`, `face_normal`).

- <a id="depth"></a>**depth**: The number of values at each index location, such
  as the `DIM` components of a vector field that is stored as cell data. A depth
  index, or depth component, selects one of the values.

- <a id="ghost-cells"></a>**ghost cells**, <a id="ghost-box"></a>**ghost box**,
  <a id="ghost-region"></a>**ghost region**, and
  <a id="ghost-cell-width"></a>**ghost cell width**: Ghost cells are storage
  outside the box of a patch. The ghost box (`hier::PatchData::getGhostBox()`)
  is the box of a patch grown by the ghost cell width
  (`hier::PatchData::getGhostCellWidth()`), the number of cells of ghost storage
  in each direction. The ghost region is the part of the ghost box outside the
  box of the patch. SAMRAI also writes "ghost width", as in
  `hier::PatchDescriptor::getMaxGhostWidth()`.

- <a id="patch-boundary"></a>**patch boundary**: The boundary of the box of a
  patch, which SAMRAI also calls the patch border. Node, side, face, and edge
  data have values on it, and adjacent patches each store a value at the same
  location (`hier::Variable::dataLivesOnPatchBorder()`). The values of the patch
  level fill pattern use "border" in another sense, for ghost cells; see level
  border.

- <a id="priority"></a>**priority**: Which patch's value is used at a location
  that several patches store. `hier::BoxGeometry` describes a priority between
  patches, applied through the `overwrite_interior` argument of
  `calculateOverlap()`. SAMRAI 2's schedules always pass true, so on one level
  the value that remains depends on the order of the transactions. On a
  coarse-fine boundary, `hier::Variable::fineBoundaryRepresentsVariable()`
  decides. State the rule that picks the value. The priority of a refine
  operator is a different thing; see equivalence class.

- <a id="fine-boundary-represents-variable"></a>**fine boundary represents
  variable** (`hier::Variable::fineBoundaryRepresentsVariable()`): For data with
  values on the patch boundary, whether the fine value or the coarse value is
  used on a coarse-fine boundary. It is a constructor argument of node, side,
  face, and edge variables, true by default; outer data variables always return
  true. A schedule reads it from the patch data factory of the destination
  (`hier::PatchDataFactory::fineBoundaryRepresentsVariable()`), which agrees
  with the variable for factories that the variable created. A refine schedule
  copies the data for which coarse values are used before it refines from
  coarser levels, and the data for which fine values are used after.

- <a id="patch-data-operations"></a>**patch data operations** and
  <a id="hierarchy-data-operations"></a>**hierarchy data operations**
  (`math::PatchCellDataOpsReal` and the other `math::Patch*DataOps*` classes,
  `math::HierarchyDataOpsReal`): Arithmetic, norms, and other operations on the
  values of one patch data index, over one patch or over a range of levels of a
  hierarchy. Each class handles one centering and data type.
  `math::HierarchyDataOpsManager::getOperationsDouble()` returns the hierarchy
  data operations for a variable. An operation with a boolean argument applies
  either to all of the data, ghost cells included, or to the interior only;
  without one, it applies to the interior only.

- <a id="samrai-vector"></a>**SAMRAI vector** (`solv::SAMRAIVectorReal`): A
  vector whose components are patch data indices over a range of levels of a
  hierarchy, all of one data type, `double` or `float`, so that a solver can
  treat the data as one vector (`addComponent()`). Each component may have a
  control volume index whose values weight it in norms and dot products, for
  example zero on coarse cells that a finer level covers. The solver package
  interfaces in `solv` are built on it.

## Data transfer

The entries below describe the standard schedules. The multiblock and locally
active variants (`xfer::MultiblockRefineSchedule`,
`xfer::LocallyActiveDataRefineSchedule`, and their coarsen counterparts) work
the same way. A multiblock schedule moves data between the blocks of a
multiblock hierarchy, each block with its own index space. A locally active
schedule moves data whose patch data indices are each active on only some
patches of a level (`hier::LocallyActiveDataPatchLevelManager`); it takes
neither a fill pattern nor a patch level fill pattern.

- <a id="refine-operator"></a>**refine operator**,
  <a id="coarsen-operator"></a>**coarsen operator**, and
  <a id="time-interpolation-operator"></a>**time interpolation operator**
  (`xfer::RefineOperator`, `xfer::CoarsenOperator`,
  `xfer::TimeInterpolateOperator`): Spatial interpolation from a coarse level to
  a fine level, restriction from a fine level to a coarse level, and
  interpolation in time between old and new source data. Operators are looked up
  by name through the grid geometry (`xfer::Geometry::lookupRefineOperator()`
  and its siblings), as in `"CONSERVATIVE_LINEAR_REFINE"`.

- <a id="stencil-width"></a>**stencil width**
  (`xfer::RefineOperator::getStencilWidth()`,
  `xfer::CoarsenOperator::getStencilWidth()`,
  `xfer::RefinePatchStrategy::getRefineOpStencilWidth()`,
  `xfer::CoarsenPatchStrategy::getCoarsenOpStencilWidth()`,
  `xfer::VariableFillPattern::getStencilWidth()`): For a refine or coarsen
  operator or a patch strategy, the ghost cells of source data that it reads.
  For a fill pattern, the ghost cell width within which it sets destination
  values. No schedule calls a fill pattern's stencil width, and
  `xfer::BoxGeometryFillPattern::getStencilWidth()` stops with an error.

- <a id="refine-algorithm"></a>**refine algorithm** and
  <a id="refine-schedule"></a>**refine schedule** (`xfer::RefineAlgorithm`,
  `xfer::RefineSchedule`): A refine algorithm records which data to fill and
  how. A refine schedule, created by the algorithm, performs the fill with
  `fillData()`. The algorithm makes a schedule for one level, which copies
  between the patches of that level; for two levels, which copies from a source
  level; or for a level of a hierarchy, an optional source level, and a coarser
  level number, which also fills from the coarser levels. A schedule remains
  valid until a regrid replaces a level it reads: the destination and source
  levels and, for a schedule that fills from coarser levels, those coarser
  levels.

- <a id="coarsen-algorithm"></a>**coarsen algorithm** and
  <a id="coarsen-schedule"></a>**coarsen schedule** (`xfer::CoarsenAlgorithm`,
  `xfer::CoarsenSchedule`): The same pair for restriction from a fine level to a
  coarser level, performed with `coarsenData()`.

- <a id="temporary-coarse-level"></a>**temporary coarse level**: A level that a
  schedule creates to hold coarse data. A coarsen schedule coarsens the fine
  data onto a coarsened copy of the fine level and copies from there to the
  destination level. With `fill_coarse_data` set in the `xfer::CoarsenAlgorithm`
  constructor, it first fills the temporary level from the coarse level. A
  refine schedule that fills from coarser levels builds a temporary coarse level
  with one box for each destination patch that has unfilled boxes: the coarsened
  bounding box of those unfilled boxes, extended to the boundary of the domain
  where it comes close. It fills that level recursively from the coarser levels
  of the hierarchy and refines from it.

- <a id="refine-item"></a>**refine item** and <a id="coarsen-item"></a>**coarsen
  item** (`xfer::RefineClasses::Data`, `xfer::CoarsenClasses::Data`): One
  registration with a refine or coarsen algorithm. A refine item names the
  destination, source, and scratch patch data indices, the old and new sources
  for time interpolation, the refine and time interpolation operators, the fill
  pattern, and whether fine values are used on a coarse-fine boundary. A coarsen
  item names the destination and source patch data indices, the coarsen
  operator, the ghost cell width to coarsen, and whether fine values are used on
  a coarse-fine boundary, which the coarsen schedule does not use.

- <a id="equivalence-class"></a>**equivalence class** (`xfer::RefineClasses`): A
  set of refine items whose destination data have the same patch data type and
  ghost cell width, and whose source data do too (`getEquivalenceClassIndex()`).
  The items of a class are ordered by ascending priority of their refine
  operators (`xfer::RefineOperator::getOperatorPriority()`), with items that
  have no refine operator last, and the first is the representative
  (`getClassRepresentative()`). This priority orders refinement only within a
  class; it is unrelated to the priority between patches. A refine schedule
  computes the overlaps of a class once, from the representative's scratch data
  and fill pattern, and uses them for every item in the class. Because the fill
  pattern is not part of the test, an item registered with a different fill
  pattern from its representative is filled with the representative's. SAMRAI 4
  also requires the fill patterns to be of the same class.

- <a id="source"></a>**source**, <a id="scratch"></a>**scratch**, and
  <a id="destination"></a>**destination**: The three patch data indices of a
  refine item. Values are copied or refined from the source into the scratch
  data, which has ghost cells wide enough for the operators and the physical
  boundary conditions, and then copied from the scratch data into the
  destination. The copy into the destination covers the whole ghost box of the
  destination, including cells that the schedule did not fill, which receive
  whatever the scratch data held. A schedule that fills from coarser levels also
  reads the source on those levels. Scratch and destination may be the same.
  SAMRAI's documentation warns against making source and scratch the same, but
  ghost filling on one level commonly does so.

- <a id="fill-box"></a>**fill box** and <a id="unfilled-box"></a>**unfilled
  box** (`xfer::FillBoxSet`): The fill boxes of a destination patch are the
  boxes that a refine schedule must set. The patch level fill pattern determines
  them: for `"DEFAULT_FILL"`, they are the box of the patch grown by the fill
  ghost width. The unfilled boxes are the parts of the fill boxes that the
  source level and its periodic images do not cover. In every form of schedule,
  parts outside the physical domain are left to the physical boundary
  conditions. A schedule that fills from coarser levels refines the rest of the
  unfilled boxes from a temporary coarse level; a schedule for one or two levels
  leaves the rest unset.

- <a id="fill-pattern"></a>**fill pattern** (`xfer::VariableFillPattern`): The
  rule that selects which indices of the scratch data the transactions of a
  refine schedule set (`xfer::VariableFillPattern::calculateOverlap()`,
  `calculateOverlapOnLevel()`). It also applies to the transactions that fill
  the temporary coarse levels of a schedule that fills from coarser levels. A
  fill pattern meant to restrict only the destination level must override
  `calculateOverlapOnLevel()` and compare the level number with the one set by
  `setTargetPatchLevelNumber()`. It does not restrict the refine operators, the
  physical boundary fill, or the copy from scratch to destination. The default,
  `xfer::BoxGeometryFillPattern`, adds no restriction to the overlap of the box
  geometries, so it sets the interior as well as the ghost cells. Name a fill
  pattern by its class.

- <a id="patch-level-fill-pattern"></a>**patch level fill pattern** (the
  `fill_pattern` argument of `xfer::RefineSchedule` and
  `xfer::RefineAlgorithm::createSchedule()`): The string, such as
  `"DEFAULT_FILL"` or `"FILL_LEVEL_BORDERS_ONLY"`, that selects which cells of
  the destination level a refine schedule fills. It applies to the whole
  schedule. SAMRAI 2 has no name for it other than the argument name; this page
  borrows SAMRAI 4's class name, `xfer::PatchLevelFillPattern`. SAMRAI 4's
  subclasses correspond to `"DEFAULT_FILL"`, `"FILL_INTERIORS_ONLY"`,
  `"FILL_LEVEL_BORDERS_ONLY"`, and `"FILL_LEVEL_BORDERS_AND_INTERIORS"`. The
  values `"FILL_PATCH_BORDERS_ONLY"`, `"FILL_PATCH_INTERIORS_AND_BORDERS_STAR"`,
  and `"FILL_PATCH_BORDERS_ONLY_STAR"` are IBSAMRAI2 additions. Name the value.
  A bare "fill pattern" means a `xfer::VariableFillPattern`; call the string the
  patch level fill pattern.

  Four of SAMRAI 4's five subclasses correspond to SAMRAI 2 values;
  `xfer::PatchLevelEnhancedFillPattern` has no counterpart. The value does not
  restrict the physical boundary fill or the copy from scratch to destination,
  so with `"FILL_INTERIORS_ONLY"` and separate scratch data, the ghost cells
  of the destination receive whatever the scratch data held. In a schedule
  that fills from coarser levels, `"FILL_LEVEL_BORDERS_ONLY"` skips the copy
  from the source level and fills only from the coarser levels.

- <a id="level-border"></a>**level border**: The ghost cells of the patches of a
  level, out to the fill ghost width, that no patch of the level covers. The
  values `"FILL_LEVEL_BORDERS_ONLY"` and `"FILL_LEVEL_BORDERS_AND_INTERIORS"`
  use the word in this sense, and `"FILL_PATCH_BORDERS_ONLY"` uses "patch
  border" for the whole ghost region of each patch. Neither is the patch
  boundary.

- <a id="fill-ghost-width"></a>**fill ghost width**
  (`xfer::RefineSchedule::getBoundaryFillGhostWidth()`): The width by which a
  refine schedule grows the boxes of destination patches to make fill boxes, and
  the width it passes to `setPhysicalBoundaryConditions()`. For a schedule made
  by a refine algorithm, it is the largest destination ghost cell width over the
  schedule's refine items; the fill boxes are grown by at least one cell if
  coarse values are used on a coarse-fine boundary for some item. For the
  schedules of temporary coarse levels, it is the largest stencil width of the
  refine operators and the refine patch strategy. `"FILL_INTERIORS_ONLY"`
  ignores it. A fill pattern can make transactions set fewer cells, but it does
  not change this width. SAMRAI calls it the boundary fill ghost width; this
  page shortens it.

- <a id="box-geometry"></a>**box geometry** and <a id="overlap"></a>**overlap**
  (`hier::BoxGeometry`, `hier::BoxOverlap`): The box geometry of patch data
  describes its index space for one centering and ghost cell width. The overlap
  of a source and a destination box geometry (`calculateOverlap()`) is the set
  of destination indices that the source can set, possibly from a periodic image
  of the source. An empty overlap means that the two patches exchange no data.
  For two boxes, write "intersect".

- <a id="schedule"></a>**schedule** and <a id="transaction"></a>**transaction**
  (`tbox::Schedule`, `tbox::Transaction`): A transaction moves the data of one
  refine or coarsen item from one source patch to one destination patch over one
  overlap, possibly from a periodic image of the source. The source or the
  destination may be on another MPI process; each process keeps only the
  transactions with a local end. A schedule is a set of transactions that run
  together. Transactions between two local patches copy directly; the others go
  through message streams. A bare "schedule" means a refine or coarsen schedule;
  name `tbox::Schedule` by its class.

- <a id="message-stream"></a>**message stream** (`tbox::MessageStream`): The
  buffer into which a schedule packs the values of its transactions for one
  other MPI process, and from which the receiving process unpacks them.

- <a id="schedule-generation-method"></a>**schedule generation method**
  (`xfer::RefineSchedule::setScheduleGenerationMethod()`, and the same function
  of `xfer::CoarsenSchedule`): How a schedule finds the source patches that
  intersect each destination patch. `"BOX_TREE"`, the default, uses a search
  tree; `"BOX_GRAPH"` uses a box graph, which pairs each destination box, grown
  by a ghost cell width, with the source boxes it intersects; and
  `"ORIG_NSQUARED"` checks every pair of patches. The function is static, so it
  sets the method for every schedule of that class created after the call.

- <a id="refine-patch-strategy"></a>**refine patch strategy**
  (`xfer::RefinePatchStrategy`): The interface through which an application sets
  physical boundary values (`setPhysicalBoundaryConditions()`), gives the
  stencil width of its own interpolation (`getRefineOpStencilWidth()`), and
  works before and after the refine operators on each fine box that is filled
  from a coarser level (`preprocessRefine()`, `postprocessRefine()`). The
  schedule also calls `setPhysicalBoundaryConditions()` on its temporary coarse
  levels, with the stencil width as the ghost cell width, even when `fillData()`
  is told not to fill physical boundaries. `xfer::CoarsenPatchStrategy` supplies
  an application's own work before and after coarsening (`preprocessCoarsen()`,
  `postprocessCoarsen()`) during a coarsen schedule; it sets no boundary values.

## Gridding and load balancing

- <a id="regrid"></a>**regrid**
  (`mesh::GriddingAlgorithm::regridAllFinerLevels()`): Rebuild the levels finer
  than a given level from the cells tagged on that level and the finer ones. A
  level may be removed if no cells are tagged, and a level whose boxes and
  processor mapping are unchanged may be kept (see kept level). The coarsest
  level is not regridded; it is built or repartitioned by `makeCoarsestLevel()`.

- <a id="kept-level"></a>**kept level** (input key `keep_unchanged_levels`,
  added by IBSAMRAI2): A level that a regrid keeps, as the same `PatchLevel`
  object, because its new boxes, in the same order, and its new processor
  mapping equal its own. The gridding algorithm calls the strategy's
  `initializeKeptLevelData()` for it instead of `initializeLevelData()`. Off by
  default.

- <a id="tag"></a>**tag** and <a id="tagged-cell"></a>**tagged cell**: A tag is
  the integer value, stored as cell data, that marks a cell for refinement
  (`mesh::TagAndInitializeStrategy`). A tagged cell is a cell so marked.

- <a id="tag-and-initialize-strategy"></a>**tag and initialize strategy**
  (`mesh::TagAndInitializeStrategy`): The interface through which the gridding
  algorithm tags cells and initializes data on new levels. Its usual
  implementation, `mesh::StandardTagAndInitialize`, tags by the methods listed
  in its input key `tagging_method` (`"GRADIENT_DETECTOR"`,
  `"RICHARDSON_EXTRAPOLATION"`, and `"REFINE_BOXES"`) and passes the
  problem-specific work to a `mesh::StandardTagAndInitStrategy`, such as a level
  integrator.

- <a id="tag-buffer"></a>**tag buffer** (`tag_buffer`, the argument of
  `mesh::GriddingAlgorithm::regridAllFinerLevels()`): The number of cells, in
  the index space of a level, by which each tag of that level is grown before
  clustering (`bufferTagsOnLevel()`), so that features stay on the finer level
  until the next regrid. The integrators that call the gridding algorithm, such
  as `algs::TimeRefinementIntegrator`, read it from input.

- <a id="error-coarsen-ratio"></a>**error coarsen ratio**
  (`mesh::StandardTagAndInitialize::getErrorCoarsenRatio()`): The ratio by which
  Richardson extrapolation coarsens a level to estimate the error: 2 or 3, or 1
  when Richardson extrapolation is not used. The smallest patch size is at least
  the largest ghost cell width in the patch descriptor times this ratio (see
  smallest patch size), so that the coarsened patches still have room for the
  ghost cells.

- <a id="clustering"></a>**clustering** and <a id="box-generator"></a>**box
  generator** (`mesh::BoxGeneratorStrategy`): Clustering covers the tagged cells
  of a level with boxes. The box generator is the object that does it. SAMRAI 2
  provides two, both based on the Berger-Rigoutsos algorithm
  (`mesh::BergerRigoutsos`, `mesh::AsyncBergerRigoutsos`).

- <a id="efficiency-tolerance"></a>**efficiency tolerance**
  (`efficiency_tolerance`): Berger-Rigoutsos splits the bounding box of the tags
  in a box when the fraction of tagged cells in that bounding box is below this
  value, if it can. The default is 0.8.

- <a id="combine-efficiency"></a>**combine efficiency** (`combine_efficiency`):
  After a split, if neither half was split further and the bounding boxes of the
  tags in the two halves together contain at least this fraction of the cells of
  the bounding box that was split, the split is undone. The default is 0.8.

- <a id="smallest-patch-size"></a>**smallest patch size** and
  <a id="largest-patch-size"></a>**largest patch size** (`smallest_patch_size`,
  `largest_patch_size`): The bounds on the size of the patches of each level, in
  cells of that level, for each direction. The smallest patch size is at least
  the largest ghost cell width in the patch descriptor times the error coarsen
  ratio, and the largest patch size is at least the smallest.
  `largest_patch_size` has no default. A patch can be smaller than the smallest
  patch size when it cannot be grown within the proper nesting boxes, or with
  `allow_patches_smaller_than_minimum_size_to_prevent_overlaps`, which periodic
  directions ignore. A patch can be larger than the largest patch size when no
  allowed cut point exists.

- <a id="proper-nesting"></a>**proper nesting**: The condition that each level
  other than the coarsest lies within the proper nesting boxes of the next
  coarser level, so that, with a positive proper nesting buffer, adjacent cells
  of the composite grid differ by at most one level. The proper nesting boxes of
  a level are the region in which the next finer level may lie: the level shrunk
  by the proper nesting buffer, except along the physical boundary. In
  IBSAMRAI2, the buffer is measured across the periodic boundary in periodic
  directions. During a regrid, the proper nesting boxes of the new levels are
  computed from the level passed to `regridAllFinerLevels()`, which the regrid
  does not rebuild (`mesh::GriddingAlgorithm::findProperNestingData()`).

- <a id="proper-nesting-buffer"></a>**proper nesting buffer**
  (`proper_nesting_buffer`): The number of coarse cells by which a finer level
  is nested within the next coarser level. The default is 1.

- <a id="load-balancer"></a>**load balancer** (`mesh::LoadBalancer`): The object
  that chops the boxes of a new level and assigns the patches to MPI processes.

- <a id="workload"></a>**workload**: The estimated cost of a cell, a box, or a
  patch. For a uniform workload, the workload of a box is its number of cells.
  If a workload patch data index is set
  (`mesh::LoadBalancer::setWorkloadPatchDataIndex()`), the workload of a cell is
  the value of that `pdat::CellData<double>` there, and the workload of a box is
  the sum of the absolute values over the box. The load balancer fills the
  workload data on the new level by constant refinement from the current levels,
  since the new level has no data yet.

- <a id="bin-packing"></a>**bin packing** (`bin_pack_method`): The assignment of
  boxes, which become patches, to MPI processes, the bins, so that each process
  gets about the average workload. The load balancer first sorts the boxes by
  decreasing workload. `"GREEDY"` (`mesh::BalanceUtilities::binPack()`) then
  assigns each box in turn to the process where it fits most tightly under the
  average workload, or, if it fits on none, to the process with the least work.
  `"SPATIAL"`, the default, orders the boxes along a Morton curve through their
  centers and cuts that order into contiguous runs of about the average
  workload, one per process, or one per box if there are fewer boxes than
  processes. An unknown value falls back to `"GREEDY"` with a warning.

## Time integration

- <a id="time-refinement-integrator"></a>**time refinement integrator**
  (`algs::TimeRefinementIntegrator`): The object that advances a hierarchy in
  time, regrids it, and synchronizes data between levels. With refined
  timestepping, finer levels take smaller timesteps than coarser ones; with
  synchronized timestepping, all levels take the same timestep. The level
  integrator decides which mode is used.

- <a id="level-integrator"></a>**level integrator**
  (`algs::TimeRefinementLevelStrategy`): The interface through which the time
  refinement integrator initializes, advances, and synchronizes the data on each
  level. `algs::HyperbolicLevelIntegrator` implements it for systems of
  hyperbolic conservation laws. A level integrator usually also implements
  `mesh::StandardTagAndInitStrategy`.

## Toolbox

- <a id="tboxpointer"></a>**`tbox::Pointer`**: SAMRAI's reference-counted smart
  pointer. Copying a `tbox::Pointer` copies the reference, not the object.
  Constructing or assigning from a `tbox::Pointer` of another type converts it
  with `dynamic_cast` through `tbox::DescribedClass`, and gives a null pointer
  if the object is not of that type. Constructing one from a raw pointer starts
  a new reference count, so wrap a raw pointer only once and copy the
  `tbox::Pointer` after that.

- <a id="tboxarray"></a>**`tbox::Array`**: SAMRAI's array class. Copying a
  `tbox::Array` shares the elements, with reference counting, instead of copying
  them. IBSAMRAI2's version takes its storage from a pool of freed blocks
  (`tbox::Allocator`), so a scratch array on a path that runs often usually
  reuses memory instead of allocating it. Elements of built-in types are not
  initialized. `resizeArray()` allocates new storage, so arrays that shared
  storage stop sharing it.

- <a id="input-database"></a>**input database** (`tbox::InputDatabase`): A
  database of keys and values read from an input file, including the whole
  parsed input. An object's input database is the block of the input file passed
  to its constructor, which configures the object.

- <a id="restart-database"></a>**restart database**
  (`tbox::RestartManager::registerRestartItem()`,
  `tbox::Serializable::putToDatabase()`): The part of a restart file that stores
  one object's saved state, under the name the object was registered with, by
  convention its object name.

- <a id="object-name"></a>**object name**: The string passed to an object's
  constructor. It identifies the object in log and error messages, as in
  `d_object_name << ":  ..."`, and names its restart database.

## Words to avoid

This table covers code comments, documentation, and pull requests in
IBSAMRAI2. Each row replaces a word only in the sense given in parentheses.
Existing SAMRAI identifiers stay as they are.

| Avoid | Write instead |
| --- | --- |
| depth, fill depth (for a number of cells measured outward, such as how far a fill reaches past a boundary) | the width that is meant, such as the fill ghost width, the ghost cell width, or the stencil width, or give the distance in cells; "depth" stays for the number of values at each index |
| fill string (for the `fill_pattern` argument of a refine schedule) | patch level fill pattern, or its value, such as `"FILL_LEVEL_BORDERS_ONLY"` |
| fill width | fill ghost width |
| spatial index (for `hier::BoxTree`) | search tree, or the class name |
| index type (for a centering's index class) | index class, or the class name |
| patch index | patch data index, or patch number, whichever is meant |
| piece (for the boxes left by `removeIntersections()` or a split) | boxes |
| owner, owns (for the patch whose value is used at a shared location) | the patch with priority, and the rule that picks it |
| wall (for a physical boundary) | physical boundary, or regular boundary for a nonperiodic one; "wall" stays for a solid boundary in the physics, such as a channel wall |
| rim (of a ghost box) | ghost region; for only the outermost cells, the ghost box minus the ghost box shrunk by one cell |
| orientation, oriented (as a synonym for axis, for side, face, or edge data) | axis; one array per axis |
| hold every face normal, hold only some face normals (for side data) | have an array for every axis, have arrays for only some axes |
| face data, face-centered (for `pdat::SideData`); side data, side-centered (for `pdat::FaceData`) | the centering's own name |
| data kind | the centering, data type, and depth, or the patch data type, whichever is meant; the data type is the type of each value, such as `double`, and the patch data type is the patch data class, such as `pdat::CellData<DIM,double>`, which fixes the centering and data type but not the depth |
| copy (for a reference or pointer) | reference, or pointer |
| geometry (for the boxes and transactions of a fill) | name its contents; "grid geometry", "patch geometry", and "box geometry" stay for SAMRAI's objects |
| receiver (for a destination patch) | destination patch, as in `dst_patch` |
| slot (for values received from another patch) | the ghost cells of the scratch data that the transaction sets, or the message stream that carries the values |
| shape, kind (of a fill pattern) | the fill pattern's class |
| heads (a class) | is the representative of the equivalence class |
| padding, natural number of stencil points (for the ghost width that an operator reads or a fill pattern sets) | stencil width |
| purity, important, and other words for an unnamed property | the property, such as "the input vector is unchanged" |
| legacy | deprecated, or name the API |
| parity, live, pin, probe (as working vocabulary from developing a change) | the precise relation or action |
| KD and other numbers from a private tracking board (in code, branch names, or pull requests) | describe the issue itself |
