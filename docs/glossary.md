# Glossary of SAMRAI terms

This page defines the terms of SAMRAI 2 as IBSAMRAI2 uses them, so that code
comments, documentation, and pull requests use SAMRAI's own words. The word in
bold is the one to write. Where it helps, an entry names the class or function
behind the term, and notes where IBSAMRAI2 differs from SAMRAI 2.4.4 or where
SAMRAI 4 uses another name. [Words to avoid](#words-to-avoid) lists words that
conflict with SAMRAI's usage, in the senses given there.

## Index space and boxes

- <a id="index-space"></a>**index space**: The integer lattice of cell indices
  of one level, fixed by the level's
  [ratio to level zero](#ratio-to-level-zero). `hier::Box::refine()` and
  `hier::Box::coarsen()` map a box between the index spaces of two levels.
  Each centering has its own index space, derived from the cell index space.

- <a id="index"></a>**index** and <a id="integer-vector"></a>**integer vector**
  (`hier::Index`, `hier::IntVector`): A cell index, and a vector of integers
  with one component per direction, as used for ratios, ghost cell widths, and
  shifts. A bare "index" means a cell index; name any other kind, such as a
  patch data index.

- <a id="box"></a>**box** (`hier::Box`): A logically rectangular set of
  indices, given by its lower and upper indices. The boxes of patches and
  levels are in cell index space. Each data class converts them to the index
  space of its centering (`pdat::SideGeometry::toSideBox()` and similar
  functions).

- <a id="chop"></a>**chop**, <a id="cut-point"></a>**cut point**, and
  <a id="cut-factor"></a>**cut factor** (`hier::BoxUtilities::chopBoxes()`): To
  chop a box is to split it into smaller boxes along cell boundaries; SAMRAI
  also writes "cut" and "split". A cut point is the index of the cell just
  above a cut. The length of each chopped box must be a multiple of the cut
  factor, so that the boxes stay aligned with the coarser grid.

- <a id="periodic-shift"></a>**periodic shift** and
  <a id="periodic-image"></a>**periodic image**: In a periodic direction, the
  periodic shift of a level is its number of cells across the physical domain;
  in other directions it is zero (`hier::GridGeometry::getPeriodicShift()`). A
  periodic image of a box or an index is that box or index translated by
  integer multiples of the periodic shift.

## Patches, levels, and hierarchies

- <a id="patch"></a>**patch** and <a id="patch-number"></a>**patch number**
  (`hier::Patch`, `hier::Patch::getPatchNumber()`): A patch is a box of cells
  on one level, together with the data defined on those cells, and is assigned
  to one MPI process. Its patch number is its position in its level.

- <a id="mpi-process"></a>**MPI process**: One process of the MPI job. SAMRAI 2
  also calls it a processor, as in `hier::ProcessorMapping`, and its number a
  rank (`tbox::SAMRAI_MPI::getRank()`). Do not write "node" for a process,
  although `tbox::SAMRAI_MPI::getNodes()` returns the number of processes.

- <a id="owner"></a>**owner**: The MPI process that a patch is assigned to.
  SAMRAI says that a process owns its patches. The owning patch of a cell is the
  patch whose box contains it; a level has one for each cell. For side, face,
  edge, and node data, a value on the boundary of two patches lies in the box of
  each, so name the rule that picks the value used there (see priority) instead
  of an owning patch, and do not call that patch the owner without saying so.

- <a id="local-patch"></a>**local patch**: A patch assigned to this MPI
  process; `hier::PatchLevel::Iterator` visits only the local patches. In
  SAMRAI 2, every process has the boxes and processor mapping of every patch of
  a level, but patch data only for its local patches. SAMRAI 4 distributes the
  boxes too.

- <a id="level"></a>**level** and <a id="level-number"></a>**level number**
  (`hier::PatchLevel`, `hier::PatchLevel::getLevelNumber()`): A level is a set
  of patches that share one index space. Its level number, usually `ln` in
  code, is its position in a patch hierarchy, and level 0 is the coarsest. A
  level can also exist outside a hierarchy, as the temporary levels of a
  schedule do.

- <a id="ratio-to-level-zero"></a>**ratio to level zero**
  (`hier::PatchLevel::getRatio()`): The ratio of the index space of a level to
  that of level 0, for each direction. A negative component `-c` means that the
  level is `c` times coarser than level 0, as for a coarsened copy of level 0
  in Richardson extrapolation (`hier::PatchLevel::setCoarsenedPatchLevel()`).

- <a id="refinement-ratio"></a>**refinement ratio**
  (`hier::PatchLevel::getRatioToCoarserLevel()`): The ratio of the index space
  of a level to that of the next coarser level, for each direction. The input
  key `ratio_to_coarser` of `mesh::GriddingAlgorithm` gives it as one `level_n`
  entry per level; finer levels without an entry use the last one given.

- <a id="patch-hierarchy"></a>**patch hierarchy** (`hier::PatchHierarchy`): The
  levels of a locally refined grid, which share one grid geometry. The
  composite grid is the finest cells of the hierarchy at each location.

- <a id="box-configuration"></a>**box configuration** and
  <a id="processor-mapping"></a>**processor mapping**
  (`hier::PatchLevel::getBoxes()`, `hier::ProcessorMapping`): The boxes of the
  patches of a level, and the MPI process that each patch is assigned to.

- <a id="physical-domain"></a>**physical domain**
  (`hier::GridGeometry::getPhysicalDomain()`): The union of a list of boxes in
  the index space of level 0. It need not be a single box.

- <a id="physical-boundary"></a>**physical boundary**,
  <a id="regular-boundary"></a>**regular boundary**, and
  <a id="periodic-boundary"></a>**periodic boundary**: The physical boundary is
  the boundary of the physical domain. A regular boundary is a non-periodic
  part of it, where boundary conditions set the ghost values; a periodic
  boundary is a part in a periodic direction, where ghost values come from
  periodic images. SAMRAI functions such as `setPhysicalBoundaryConditions()`
  use "physical boundary" for the regular boundary only.

- <a id="boundary-box"></a>**boundary box** (`hier::BoundaryBox`): A box of
  cells just outside a patch, one cell wide normal to the face, edge, or node
  of the patch that it touches. Its codimension
  (`hier::BoundaryBox::getBoundaryType()`) is 1 at a face, `DIM` at a node, and
  2 at an edge in three spatial dimensions.

- <a id="location-index"></a>**location index**
  (`hier::BoundaryBox::getLocationIndex()`): The number of the face, edge, or
  node of a patch that a boundary box lies on. For codimension 1, location
  index `2 d` is the lower boundary and `2 d + 1` the upper boundary in
  direction `d`.

- <a id="coarse-fine-boundary"></a>**coarse-fine boundary**
  (`hier::CoarseFineBoundary`): The boundary boxes of a fine level along its
  coarse-fine interface: the part of the level's boundary that is shared with
  no other patch of the level or periodic image of one, and that does not lie
  on a regular boundary.

## Variables and patch data

- <a id="variable"></a>**variable** (`hier::Variable`): A description of a
  quantity: its name, an instance number, and the patch data factory that
  creates its storage. The subclass, such as `pdat::CellVariable`, fixes the
  centering, data type, and depth. A variable holds no values.

- <a id="variable-context"></a>**variable context** (`hier::VariableContext`):
  A label that distinguishes data for the same variable, such as current, new,
  and scratch data.

- <a id="patch-data-index"></a>**patch data index**: The integer that
  identifies one patch data component in the patch descriptor, and so the same
  data on every patch. The variable database assigns one to each variable and
  context (`hier::VariableDatabase::registerVariableAndContext()`). SAMRAI
  also calls it a component, as in `hier::ComponentSelector`; do not confuse
  it with a depth component.

- <a id="patch-data"></a>**patch data** and
  <a id="patch-data-factory"></a>**patch data factory**: Patch data is the
  storage for one patch data index on one patch, which the patch data factory
  of that index creates.

- <a id="interior"></a>**interior** (`hier::PatchData::getBox()`): The box of a
  patch, as opposed to its ghost region. For node, side, face, and edge data,
  the values on the patch boundary are interior values.

- <a id="centering"></a>**centering**, <a id="cell-data"></a>**cell data**,
  <a id="node-data"></a>**node data**, and <a id="edge-data"></a>**edge data**:
  The centering is the location of data values relative to a cell: cell
  centers for cell data, cell vertices for node data, the centers of cell
  sides for side and face data, and cell edges for edge data. Name the
  centering by its data, as in "side data".

- <a id="node"></a>**node**: Most often a cell vertex, where node data have
  values. SAMRAI also uses "node" for a node of a tree or a graph, such as
  `hier::BoxTreeNode`; say so when that is meant. For a process, write
  [MPI process](#mpi-process).

- <a id="staggered-data"></a>**staggered data**: Side, face, and edge data:
  centerings that store one array per axis. The term comes from the
  literature; SAMRAI does not use it.

- <a id="side-data"></a>**side data** and <a id="face-data"></a>**face data**
  (`pdat::SideData`, `pdat::FaceData`): Two centerings with the same locations,
  the centers of cell sides, each with one array per axis. Side data index
  every array `(i, j, k)`, like cell data, and may have arrays for only some
  axes; face data permute the indices of each array so that the normal
  direction comes first, as `(j, k, i)` for axis 1 in three spatial
  dimensions. They are different patch data types; call each by its own name.

- <a id="index-class"></a>**index class**: The class that indexes the values of
  a centering: `pdat::CellIndex`, `NodeIndex`, `SideIndex`, `FaceIndex`, or
  `EdgeIndex`.

- <a id="axis"></a>**axis**: For side, face, and edge data, the direction that
  selects one of the arrays: the normal direction for side and face data, and
  the tangent direction for edge data (`getAxis()` of the index classes). The
  side and face data functions call it the normal (`side_normal`,
  `face_normal`).

- <a id="depth"></a>**depth**: The number of values at each index location,
  such as the `DIM` components of a vector field stored as cell data. A depth
  index, or depth component, selects one of the values.

- <a id="ghost-cells"></a>**ghost cells**, <a id="ghost-box"></a>**ghost box**,
  <a id="ghost-region"></a>**ghost region**, and
  <a id="ghost-cell-width"></a>**ghost cell width**: Ghost cells are storage
  outside the box of a patch. The ghost box (`hier::PatchData::getGhostBox()`)
  is the box of the patch grown by the ghost cell width
  (`hier::PatchData::getGhostCellWidth()`), and the ghost region is the ghost
  box minus the box of the patch. SAMRAI also writes "ghost width".

- <a id="patch-boundary"></a>**patch boundary**: The boundary of the box of a
  patch, which SAMRAI also calls the patch border. Node, side, face, and edge
  data have values on it, so adjacent patches each store a value at the same
  location (`hier::Variable::dataLivesOnPatchBorder()`). The values of the
  patch level fill pattern use "border" in another sense; see
  [level border](#level-border).

- <a id="priority"></a>**priority**: Which patch's value is used at a location
  that several patches store. On one level, `hier::BoxGeometry` decides it
  through the `overwrite_interior` argument of `calculateOverlap()`; on a
  coarse-fine boundary, `hier::Variable::fineBoundaryRepresentsVariable()`
  decides. The priority of a refine operator is a different thing; see
  [equivalence class](#equivalence-class).

## Data transfer

The entries below describe the standard schedules. The multiblock and locally
active variants work the same way.

- <a id="refine-operator"></a>**refine operator**,
  <a id="coarsen-operator"></a>**coarsen operator**, and
  <a id="time-interpolation-operator"></a>**time interpolation operator**
  (`xfer::RefineOperator`, `xfer::CoarsenOperator`,
  `xfer::TimeInterpolateOperator`): Spatial interpolation from a coarse level
  to a fine level, restriction from a fine level to a coarse level, and
  interpolation in time between old and new source data. Operators are looked
  up by name through the grid geometry, as in `"CONSERVATIVE_LINEAR_REFINE"`
  (`xfer::Geometry::lookupRefineOperator()`).

- <a id="stencil-width"></a>**stencil width**
  (`xfer::RefineOperator::getStencilWidth()`,
  `xfer::RefinePatchStrategy::getRefineOpStencilWidth()`, and their coarsen
  counterparts): The ghost cells of source data that an operator or a patch
  strategy reads. For a fill pattern
  (`xfer::VariableFillPattern::getStencilWidth()`), it is the ghost cell width
  within which the pattern sets values.

- <a id="refine-algorithm"></a>**refine algorithm** and
  <a id="refine-schedule"></a>**refine schedule** (`xfer::RefineAlgorithm`,
  `xfer::RefineSchedule`): A refine algorithm records which data to fill and
  how; the refine schedule it creates for given levels performs the fill
  (`fillData()`). A schedule copies within one level, from a source level, or,
  given a coarser level number, also from the coarser levels of a hierarchy.
  It stays valid until a regrid replaces a level that it reads.

- <a id="coarsen-algorithm"></a>**coarsen algorithm** and
  <a id="coarsen-schedule"></a>**coarsen schedule** (`xfer::CoarsenAlgorithm`,
  `xfer::CoarsenSchedule`): The same pair for restriction from a fine level to
  a coarser level, performed with `coarsenData()`.

- <a id="temporary-coarse-level"></a>**temporary coarse level**: A level that a
  schedule creates to hold coarse data. A refine schedule that fills from
  coarser levels builds one from the coarsened unfilled boxes of the
  destination, fills it recursively, and refines from it. A coarsen schedule
  coarsens onto one and copies from there to the coarse level.

- <a id="refine-item"></a>**refine item** and <a id="coarsen-item"></a>**coarsen
  item** (`xfer::RefineClasses::Data`, `xfer::CoarsenClasses::Data`): One
  registration with a refine or coarsen algorithm. A refine item names the
  destination, source, and scratch patch data indices, the operators, and the
  fill pattern; a coarsen item names the destination and source indices and
  the coarsen operator.

- <a id="equivalence-class"></a>**equivalence class** (`xfer::RefineClasses`):
  A set of refine items whose destination data have the same patch data type
  and ghost cell width, and whose source data do too. A refine schedule
  computes the overlaps of a class once, from its first item, the
  representative (`getClassRepresentative()`), and uses them for every item,
  including the representative's fill pattern. Items with a refine operator
  come first, by ascending priority
  (`xfer::RefineOperator::getOperatorPriority()`), and among equal priorities
  the item registered last comes first; items without a refine operator follow,
  in registration order. All of IBSAMRAI2's refine operators have priority 0,
  so the representative is the item registered last with a refine operator or,
  if no item has one, the item registered first.

- <a id="source"></a>**source**, <a id="scratch"></a>**scratch**, and
  <a id="destination"></a>**destination**: The three patch data indices of a
  refine item. Values are copied or refined from the source into the scratch
  data, whose ghost cells are wide enough for the operators and the boundary
  conditions, and then copied from the scratch data into the destination.
  Scratch and destination may be the same.

- <a id="fill-box"></a>**fill box** and <a id="unfilled-box"></a>**unfilled
  box** (`xfer::FillBoxSet`): The fill boxes of a destination patch are the
  boxes that a refine schedule must set, fixed by the patch level fill pattern
  and the fill ghost width. The unfilled boxes are the parts that the source
  level and its periodic images do not cover. Unfilled boxes outside the
  physical domain in non-periodic directions are left to the boundary
  conditions, and a schedule that fills from coarser levels refines the rest
  from a temporary coarse level.

- <a id="fill-pattern"></a>**fill pattern** (`xfer::VariableFillPattern`): A
  class that restricts which indices of the scratch data the transactions of a
  refine schedule set (`calculateOverlap()`). It applies on the temporary
  coarse levels too; a pattern meant only for the destination level overrides
  `calculateOverlapOnLevel()` to check the level number. The default,
  `xfer::BoxGeometryFillPattern`, adds no restriction.

- <a id="patch-level-fill-pattern"></a>**patch level fill pattern** (the
  `fill_pattern` argument of `xfer::RefineSchedule` and
  `xfer::RefineAlgorithm::createSchedule()`): The string, such as
  `"DEFAULT_FILL"` or `"FILL_LEVEL_BORDERS_ONLY"`, that selects which cells of
  the destination level a refine schedule fills. SAMRAI 2 has no name for it;
  this page borrows SAMRAI 4's class name, `xfer::PatchLevelFillPattern`. The
  values `"FILL_PATCH_BORDERS_ONLY"`,
  `"FILL_PATCH_INTERIORS_AND_BORDERS_STAR"`, and
  `"FILL_PATCH_BORDERS_ONLY_STAR"` are IBSAMRAI2 additions.

- <a id="level-border"></a>**level border**: The ghost cells of the patches of
  a level, out to the fill ghost width, that no patch of the level covers, as
  in `"FILL_LEVEL_BORDERS_ONLY"`. `"FILL_PATCH_BORDERS_ONLY"` uses "patch
  border" for the whole ghost region of each patch. Neither is the
  [patch boundary](#patch-boundary).

- <a id="fill-ghost-width"></a>**fill ghost width**
  (`xfer::RefineSchedule::getBoundaryFillGhostWidth()`): The width by which a
  refine schedule grows the boxes of destination patches to make fill boxes,
  and which it passes to `setPhysicalBoundaryConditions()`. For a schedule made
  by a refine algorithm, it is the largest destination ghost cell width of its
  items. SAMRAI calls it the boundary fill ghost width.

- <a id="overlap"></a>**overlap** and <a id="box-geometry"></a>**box geometry**:
  The overlap of a source and a destination patch is the set of destination
  indices that the source can set, possibly from a periodic image of the
  source. The box geometry of the patch data (`hier::BoxGeometry`) computes it
  from the centering and the ghost cell width. For two boxes, write
  "intersect".

- <a id="schedule"></a>**schedule** and <a id="transaction"></a>**transaction**
  (`tbox::Schedule`, `tbox::Transaction`): A transaction moves the data of one
  item from one source patch to one destination patch over one overlap; either
  end may be on another MPI process. A `tbox::Schedule` runs a set of
  transactions together. A bare "schedule" means a refine or coarsen schedule.

## Gridding and load balancing

- <a id="regrid"></a>**regrid**
  (`mesh::GriddingAlgorithm::regridAllFinerLevels()`): Rebuild the levels finer
  than a given level from the cells tagged on that level and the finer ones.
  The coarsest level is built or repartitioned by `makeCoarsestLevel()`
  instead.

- <a id="kept-level"></a>**kept level** (input key `keep_unchanged_levels`,
  added by IBSAMRAI2): A level that a regrid keeps, as the same `PatchLevel`
  object, because its new boxes and processor mapping equal its own. The tag
  and initialize strategy must support it (`canKeepUnchangedLevels()`) and
  initializes it with `initializeKeptLevelData()` instead of
  `initializeLevelData()`.

- <a id="tag"></a>**tag** and <a id="tagged-cell"></a>**tagged cell**: A tag is
  the integer value, stored as cell data, that marks a cell for refinement. A
  tagged cell is a cell so marked.

- <a id="tag-buffer"></a>**tag buffer** (the `tag_buffer` argument of
  `mesh::GriddingAlgorithm::regridAllFinerLevels()`): The number of cells by
  which each tag is grown before clustering, so that features stay on the
  finer level until the next regrid.

- <a id="clustering"></a>**clustering** and <a id="box-generator"></a>**box
  generator** (`mesh::BoxGeneratorStrategy`): Clustering covers the tagged
  cells of a level with boxes, and the box generator is the object that does
  it. SAMRAI 2's box generators use the Berger-Rigoutsos algorithm
  (`mesh::BergerRigoutsos`, `mesh::AsyncBergerRigoutsos`).

- <a id="proper-nesting"></a>**proper nesting** and
  <a id="proper-nesting-buffer"></a>**proper nesting buffer**
  (`proper_nesting_buffer`): Proper nesting is the condition that each level
  other than the coarsest lies within the next coarser level shrunk by the
  proper nesting buffer, a number of coarse cells (default 1), except along the
  physical boundary. In IBSAMRAI2, the buffer is measured across periodic
  boundaries.

- <a id="load-balancer"></a>**load balancing**,
  <a id="workload"></a>**workload**, and <a id="bin-packing"></a>**bin
  packing**: Load balancing chops the boxes of a new level and assigns the
  resulting patches to MPI processes; the load balancer
  (`mesh::LoadBalancer`) does it. The workload is the estimated cost of a
  cell, a box, or a patch: its number of cells, or the sum over it of the cell
  data set by `setWorkloadPatchDataIndex()`. Bin packing assigns the boxes to
  processes, the bins, so that each gets about the average workload.

## Words to avoid

Each row gives a word that conflicts with SAMRAI's usage, in the sense in
parentheses, and the word to write instead. Existing SAMRAI identifiers stay as
they are.

| Avoid | Write instead |
| --- | --- |
| depth, fill depth (for a number of cells measured outward) | fill ghost width, ghost cell width, or stencil width, whichever is meant; "depth" is the number of values at each index |
| fill width | fill ghost width |
| fill string (for the `fill_pattern` argument of a refine schedule) | patch level fill pattern, or its value, such as `"FILL_LEVEL_BORDERS_ONLY"` |
| spatial index (for `hier::BoxTree`) | search tree |
| index type (for a centering's index class) | index class |
| patch index | patch data index, or patch number, whichever is meant |
| piece (for the boxes left by `removeIntersections()` or a split) | boxes |
| owner, owns (for the patch whose value is used at a shared location) | the patch with priority |
| wall (for a physical boundary) | physical boundary, or regular boundary; "wall" stays for a solid boundary in the physics |
| orientation (for the axis of side, face, or edge data) | axis |
| face data (for `pdat::SideData`), side data (for `pdat::FaceData`) | the centering's own name |
| padding (for a stencil width) | stencil width |
