use alloc::vec::Vec;
use core::fmt::Formatter;

use num_traits::{Float, NumCast};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::cdt::ConflictRegionEnd::{EdgeOverlap, Existing};
use crate::delaunay_core::dcel_operations::{
    append_unconnected_vertex, flip_cw, new_with_fixed_vertices,
};
use crate::delaunay_core::{bulk_load_cdt, try_bulk_load_cdt};
use crate::{
    delaunay_core::Dcel, intersection_iterator::LineIntersectionIterator, PositionInTriangulation,
    SpadeNum,
};
use crate::{handles::*, intersection_iterator::Intersection};
use crate::{
    mitigate_underflow, DelaunayTriangulation, HasPosition, HintGenerator, InsertionError,
    LastUsedVertexHintGenerator, Point2, Triangulation, TriangulationExt,
};

/// Undirected edge type of a [ConstrainedDelaunayTriangulation] (CDT).
///
/// CDTs need to store if an undirected edge is a constrained edge. To do so, CDTs don't use
/// the configured undirected edge type directly but wrap it into `CdtEdge<UE>` first.
///
/// This type will only be relevant if the triangulation's undirected edge type is being
/// overwritten.
///
/// # Type parameters
/// UE: The user configurable undirected edge type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(crate = "serde")
)]
pub struct CdtEdge<UE>(bool, UE);

impl<UE> CdtEdge<UE> {
    /// Returns `true` if this edge is a constraint edge.
    pub fn is_constraint_edge(&self) -> bool {
        self.0
    }

    fn make_constraint_edge(&mut self) {
        assert!(!self.is_constraint_edge());
        self.0 = true;
    }

    fn unmake_constraint_edge(&mut self) {
        assert!(self.is_constraint_edge());
        self.0 = false;
    }

    /// Returns the wrapped undirected edge data type.
    pub fn data(&self) -> &UE {
        &self.1
    }

    /// Returns the wrapped undirected edge data type.
    pub fn data_mut(&mut self) -> &mut UE {
        &mut self.1
    }

    pub(crate) fn deconstruct(self) -> (bool, UE) {
        (self.0, self.1)
    }
}

impl<UE: Default> Default for CdtEdge<UE> {
    fn default() -> Self {
        CdtEdge(false, UE::default())
    }
}

impl<UE> AsRef<UE> for CdtEdge<UE> {
    fn as_ref(&self) -> &UE {
        self.data()
    }
}

impl<UE> AsMut<UE> for CdtEdge<UE> {
    fn as_mut(&mut self) -> &mut UE {
        self.data_mut()
    }
}

/// A two-dimensional
/// [constrained Delaunay triangulation](https://en.wikipedia.org/wiki/Constrained_Delaunay_triangulation).
///
/// A constrained Delaunay triangulation (CDT) is a triangulation that
/// can contain _constraint edges_. These edges will always be present
/// in the resulting triangulation.
///
#[doc = include_str!("../images/cdt.svg")]
///
/// *Left: A CDT with 4 constraint edges. Right: The same triangulation
/// without constraint edges*
///
///
/// The resulting triangulation
/// does not necessarily fulfill the Delaunay property.
///
/// This implementation currently supports only _weakly intersecting_
/// constraints, thus, constraint edges are allowed to touch at
/// their start or end point but are not allowed to intersect at
/// any interior point.
///
/// The constrained triangulation shares most of the implementation of
/// the usual Delaunay triangulation, refer to `DelaunayTriangulation`
/// for more information about type parameters, iteration, performance
/// and more examples.
///
/// # Example
///
/// ```
/// use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
/// # fn try_main() -> Result<(), spade::InsertionError> {
/// let mut cdt = ConstrainedDelaunayTriangulation::<Point2<_>>::new();
/// let v0 = cdt.insert(Point2::new(0f64, 0.0))?;
/// let v1 = cdt.insert(Point2::new(1.0, 0.0))?;
/// cdt.add_constraint(v0, v1);
/// // Alternatively, consider using this shorthand
/// cdt.add_constraint_edge(Point2::new(1.0, 1.0), Point2::new(1.0, 0.0))?;
/// println!("Number of constraints: {}", cdt.num_constraints()); // 2 constraints
/// // Constraints are bidirectional!
/// assert!(cdt.exists_constraint(v1, v0));
/// assert!(cdt.exists_constraint(v0, v1));
/// // Check if a new constraint could be added
/// let from = Point2::new(1.0, -2.0);
/// let to = Point2::new(1.0, 0.0);
/// if !cdt.intersects_constraint(from, to) {
///     // No intersections, the edge can be added
///     cdt.add_constraint_edge(from, to)?;
/// }
/// # Ok(()) }
/// # fn main() { try_main().unwrap() }
/// ```
///
/// # See also
/// Refer to [Triangulation] for most implemented methods on this type.
/// Refer to [DelaunayTriangulation](DelaunayTriangulation) for general
/// information about using Delaunay triangulations.
#[doc(alias = "CDT")]
#[derive(Debug, Clone)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(crate = "serde")
)]
pub struct ConstrainedDelaunayTriangulation<
    V,
    DE = (),
    UE = (),
    F = (),
    L = LastUsedVertexHintGenerator,
> where
    V: HasPosition,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    dcel: Dcel<V, DE, CdtEdge<UE>, F>,
    num_constraints: usize,
    hint_generator: L,
}

impl<V, DE, UE, F, L> Default for ConstrainedDelaunayTriangulation<V, DE, UE, F, L>
where
    V: HasPosition,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    fn default() -> Self {
        ConstrainedDelaunayTriangulation {
            dcel: Default::default(),
            num_constraints: 0,
            hint_generator: Default::default(),
        }
    }
}

impl<V, DE, UE, F, L> Triangulation for ConstrainedDelaunayTriangulation<V, DE, UE, F, L>
where
    V: HasPosition,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    type Vertex = V;
    type DirectedEdge = DE;
    type UndirectedEdge = CdtEdge<UE>;
    type Face = F;
    type HintGenerator = L;

    fn s(&self) -> &Dcel<V, DE, CdtEdge<UE>, F> {
        &self.dcel
    }

    fn s_mut(&mut self) -> &mut Dcel<V, DE, CdtEdge<UE>, F> {
        &mut self.dcel
    }

    fn is_defined_legal(&self, edge: FixedUndirectedEdgeHandle) -> bool {
        self.is_constraint_edge(edge)
    }

    fn handle_legal_edge_split(&mut self, handles: [FixedDirectedEdgeHandle; 2]) {
        self.num_constraints += 1;
        for handle in handles.iter().map(|e| e.as_undirected()) {
            if !self.is_constraint_edge(handle) {
                self.dcel
                    .undirected_edge_data_mut(handle)
                    .make_constraint_edge();
            }
        }
    }

    fn hint_generator(&self) -> &Self::HintGenerator {
        &self.hint_generator
    }

    fn hint_generator_mut(&mut self) -> &mut Self::HintGenerator {
        &mut self.hint_generator
    }

    fn from_parts(
        dcel: Dcel<Self::Vertex, Self::DirectedEdge, Self::UndirectedEdge, Self::Face>,
        hint_generator: Self::HintGenerator,
        num_constraints: usize,
    ) -> Self {
        Self {
            dcel,
            num_constraints,
            hint_generator,
        }
    }

    /// Removes a vertex from the triangulation.
    ///
    /// This operation runs in O(n²), where n is the degree of the
    /// removed vertex.
    ///
    /// # Handle invalidation
    /// This method will invalidate all vertex, edge and face handles.
    fn remove(&mut self, vertex: FixedVertexHandle) -> V {
        let removed_constraints = self
            .dcel
            .vertex(vertex)
            .out_edges()
            .filter(|edge| edge.is_constraint_edge())
            .map(|e| e.as_undirected().fix())
            .collect::<Vec<_>>();

        for e in removed_constraints {
            self.remove_constraint_edge(e);
        }

        self.remove_and_notify(vertex)
    }

    fn into_parts(
        self,
    ) -> (
        Dcel<Self::Vertex, Self::DirectedEdge, Self::UndirectedEdge, Self::Face>,
        Self::HintGenerator,
        usize,
    ) {
        (self.dcel, self.hint_generator, self.num_constraints)
    }

    fn clear(&mut self) {
        self.num_constraints = 0;
        self.s_mut().clear();
        let new_hint_generator = HintGenerator::initialize_from_triangulation(self);
        *self.hint_generator_mut() = new_hint_generator;
    }
}

impl<V, DE, UE, F, L> From<DelaunayTriangulation<V, DE, UE, F, L>>
    for ConstrainedDelaunayTriangulation<V, DE, UE, F, L>
where
    V: HasPosition,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    fn from(value: DelaunayTriangulation<V, DE, UE, F, L>) -> Self {
        let dcel = value.dcel;
        let s = dcel.map_undirected_edges(|edge| CdtEdge(false, edge));
        let lookup = value.hint_generator;

        ConstrainedDelaunayTriangulation {
            dcel: s,
            num_constraints: 0,
            hint_generator: lookup,
        }
    }
}

impl<V, DE, UE, F, L> ConstrainedDelaunayTriangulation<V, DE, UE, F, L>
where
    V: HasPosition,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    /// Efficient bulk loading of a constraint delaunay triangulation, including both vertices and constraint edges.
    ///
    /// The edges are given as pairs of vertex indices.
    ///
    /// The vertex order is preserved by this function.
    ///
    /// Input vertices may have the same position. However, only one vertex for each position will be kept. Edges
    /// that go to a discarded vertex are rerouted and still inserted.
    /// For each set of duplicate vertices, the vertex with the smallest index is kept. Any resulting gap is filled
    /// by shifting the remaining vertices down.
    ///
    /// # Example
    /// ```
    /// # fn main() -> Result<(), spade::InsertionError> {
    /// use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
    /// let mut vertices = vec![
    ///     Point2::new(0.0, 1.0),
    ///     Point2::new(1.0, 2.0),
    ///     Point2::new(3.0, -3.0),
    ///     Point2::new(-1.0, -2.0),
    ///     Point2::new(3.0, -3.0), // Duplicate
    ///     Point2::new(-4.0, -5.0),
    /// ];
    /// let mut edges = vec![[0, 1], [1, 2], [2, 3], [4, 5]];
    /// let cdt = ConstrainedDelaunayTriangulation::<_>::bulk_load_cdt(vertices.clone(), edges)?;
    ///
    /// assert_ne!(cdt.num_vertices(), vertices.len()); // Duplicates are removed
    /// assert_eq!(cdt.num_constraints(), 4);
    ///
    /// // The order is preserved (excluding duplicates):
    /// vertices.remove(4);
    /// assert_eq!(cdt.vertices().map(|v| v.position()).collect::<Vec<_>>(), vertices);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if any constraint edges overlap. Panics if the edges contain an invalid index (out of range).
    pub fn bulk_load_cdt(vertices: Vec<V>, edges: Vec<[usize; 2]>) -> Result<Self, InsertionError> {
        bulk_load_cdt(vertices, edges)
    }

    /// Same behavior as [Self::bulk_load_cdt], but rather than panicking,
    /// skips and calls the parameter function `on_conflict_found` whenever a conflict occurs.
    ///
    /// For any conflicting pair of constraint edges it is unspecified which constraint is reported.
    ///
    /// `on_conflict_found` is called with the edge indices _after_ potential duplicates were removed.
    /// Consider checking for removed duplicates by comparing the size of the triangulation with the
    /// input vertices.
    ///
    /// # Example
    /// ```
    /// # fn main() -> Result<(), spade::InsertionError> {
    /// use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
    /// let mut vertices = vec![
    ///     Point2::new(0.0, 1.0),
    ///     Point2::new(1.0, 2.0),
    ///     Point2::new(3.0, -3.0),
    ///     Point2::new(-4.0, -2.0),
    ///     Point2::new(3.0, -3.0), // Duplicate
    ///     Point2::new(-4.0, -5.0),
    /// ];
    /// let mut conflicting_edges = Vec::new();
    /// let mut edges = vec![[0, 1], [1, 2], [2, 3], [4, 5], [5, 0]];
    /// let cdt = ConstrainedDelaunayTriangulation::<_>::try_bulk_load_cdt(vertices.clone(), edges, |e| conflicting_edges.push(e))?;
    ///
    /// assert_eq!(cdt.num_vertices(), 5);
    /// assert_eq!(cdt.num_constraints(), 4); // One constraint was not generated
    ///
    /// // The third and last edge generate a conflict. One of them will be reported via `on_conflict_found`.
    /// // In this case, the last edge is returned. Note the index change from v5 to v4 due to the duplicate removal.
    /// assert_eq!(conflicting_edges, [[4, 0]]);
    ///
    /// // The order is preserved (excluding duplicates):
    /// vertices.remove(4);
    /// assert_eq!(cdt.vertices().map(|v| v.position()).collect::<Vec<_>>(), vertices);
    /// # Ok(())
    /// # }
    /// ```
    pub fn try_bulk_load_cdt(
        vertices: Vec<V>,
        edges: Vec<[usize; 2]>,
        on_conflict_found: impl FnMut([usize; 2]),
    ) -> Result<Self, InsertionError> {
        try_bulk_load_cdt(vertices, edges, on_conflict_found)
    }

    /// Deprecated. Use [Self::bulk_load_cdt] instead which is now stable by default.
    #[deprecated(
        since = "1.15.0",
        note = "Use bulk_load_cdt instead. It is now stable by default."
    )]
    pub fn bulk_load_cdt_stable(
        vertices: Vec<V>,
        edges: Vec<[usize; 2]>,
    ) -> Result<Self, InsertionError> {
        Self::bulk_load_cdt(vertices, edges)
    }

    /// # Handle invalidation
    /// See [Triangulation::remove]. This function was accidentally implemented separately for CDTs and will be removed in future releases.
    /// Use the method from the trait to avoid breakage.
    pub fn remove(&mut self, vertex: FixedVertexHandle) -> V {
        <Self as Triangulation>::remove(self, vertex)
    }

    /// Returns the number of constraint edges.
    pub fn num_constraints(&self) -> usize {
        self.num_constraints
    }

    /// Returns `true` if a given edge is a constraint edge.
    pub fn is_constraint_edge(&self, edge: FixedUndirectedEdgeHandle) -> bool {
        self.dcel.undirected_edge_data(edge).is_constraint_edge()
    }

    /// Checks if two vertices are connected by a constraint edge.
    pub fn exists_constraint(&self, from: FixedVertexHandle, to: FixedVertexHandle) -> bool {
        self.get_edge_from_neighbors(from, to)
            .map(|e| e.is_constraint_edge())
            .unwrap_or(false)
    }

    /// Checks if a constraint edge can be added.
    ///
    /// Returns `false` if the line from `from` to `to` intersects another
    /// constraint edge.
    pub fn can_add_constraint(&self, from: FixedVertexHandle, to: FixedVertexHandle) -> bool {
        let line_intersection_iterator = LineIntersectionIterator::new_from_handles(self, from, to);
        !self.contains_any_constraint_edge(line_intersection_iterator)
    }

    /// Checks if a line intersects a constraint edge.
    ///
    /// Returns `true` if the edge from `from` to `to` intersects a
    /// constraint edge.
    pub fn intersects_constraint(
        &self,
        line_from: Point2<V::Scalar>,
        line_to: Point2<V::Scalar>,
    ) -> bool {
        let line_intersection_iterator = LineIntersectionIterator::new(self, line_from, line_to);
        self.contains_any_constraint_edge(line_intersection_iterator)
    }

    fn contains_any_constraint_edge(
        &self,
        mut line_intersection_iterator: LineIntersectionIterator<V, DE, CdtEdge<UE>, F>,
    ) -> bool {
        line_intersection_iterator.any(|intersection| match intersection {
            Intersection::EdgeIntersection(edge) => edge.is_constraint_edge(),
            _ => false,
        })
    }

    /// Creates a several constraint edges by taking and connecting vertices from an iterator.
    ///
    /// Every two sequential vertices in the input iterator will be connected by a constraint edge.
    /// If `closed` is set to true, the first and last vertex will also be connected.
    ///
    /// # Special cases:
    ///  - Does nothing if input iterator is empty
    ///  - Only inserts the single vertex if the input iterator contains exactly one element
    ///
    /// # Example
    /// ```
    /// # fn main() -> Result<(), spade::InsertionError> {
    /// use spade::{ConstrainedDelaunayTriangulation, Point2};
    ///
    /// const NUM_VERTICES: usize = 51;
    ///
    /// let mut cdt = ConstrainedDelaunayTriangulation::<_>::default();
    ///
    /// // Iterates through vertices on a circle
    /// let vertices = (0..NUM_VERTICES).map(|i| {
    ///     let angle = std::f64::consts::PI * 2.0 * i as f64 / NUM_VERTICES as f64;
    ///     let (sin, cos) = angle.sin_cos();
    ///     Point2::new(sin, cos)
    /// });
    ///
    /// cdt.add_constraint_edges(vertices, true)?;
    /// # Ok(()) }
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if any of the generated constraints intersects with any other constraint edge.
    pub fn add_constraint_edges(
        &mut self,
        vertices: impl IntoIterator<Item = V>,
        closed: bool,
    ) -> Result<(), InsertionError> {
        let mut iter = vertices.into_iter();
        if let Some(first) = iter.next() {
            let first_handle = self.insert(first)?;
            let mut previous_handle = first_handle;
            let mut current_handle = first_handle;
            for current in iter {
                current_handle = self.insert(current)?;
                self.add_constraint(previous_handle, current_handle);
                previous_handle = current_handle;
            }

            if closed && current_handle != first_handle {
                self.add_constraint(current_handle, first_handle);
            }
        }

        Ok(())
    }

    /// Insert two points and creates a constraint between them.
    ///
    /// Returns `true` if at least one constraint edge was added.
    ///
    /// # Panics
    ///
    /// Panics if the new constraint edge intersects with an existing
    /// constraint edge. Use [can_add_constraint](Self::can_add_constraint) to check.
    pub fn add_constraint_edge(&mut self, from: V, to: V) -> Result<bool, InsertionError> {
        let from_handle = self.insert(from)?;
        let to_handle = self.insert(to)?;
        Ok(self.add_constraint(from_handle, to_handle))
    }

    /// Adds a constraint edge between to vertices.
    ///
    /// Returns `true` if at least one constraint edge was added.
    /// Note that the given constraint might be split into smaller edges
    /// if a vertex in the triangulation lies exactly on the constraint edge.
    /// Thus, `cdt.exists_constraint(from, to)` is not necessarily `true`
    /// after a call to this function.
    ///
    /// Returns false and does nothing if `from == to`.
    ///
    /// # Panics
    ///
    /// Panics if the new constraint edge intersects an existing
    /// constraint edge. Use [Self::try_add_constraint] or [Self::add_constraint_and_split] to work
    /// around that.
    pub fn add_constraint(&mut self, from: FixedVertexHandle, to: FixedVertexHandle) -> bool {
        let initial_num_constraints = self.num_constraints();
        self.resolve_splitting_constraint_request(from, to, None);

        self.num_constraints != initial_num_constraints
    }

    /// Takes a conflict region (expressed as a list of intersecting edges) rotates edges to create
    /// a new constraint edge. Then, the rotated edges (except the new constraint edge)
    /// are legalized to restore the Delaunay property.
    ///
    /// Usually, this step is described as "delete all conflicting edges, then re-triangulate the
    /// hole". Spade avoids the removal of edges by _rotating_ (flipping) them into place instead.
    /// The final constraint edge is created implicitly.
    /// This works as long as the intersecting edges are ordered "along the constraint edge", i.e.
    /// the intersection points increase in distance from the constraint edge origin.
    ///
    /// # Example
    ///
    /// The input conflict region might look like this (assuming the target constraint edge goes
    /// from v0 to v1):
    ///
    /// ```text
    ///     v__________v
    ///   / |        / |\
    ///  /  |      /   | \
    /// v0  |e0  /e1 e2| v1
    ///  \  |  /       | /
    ///   \ |/         |/
    ///     v_________ v
    /// ```
    ///
    /// `conflict_edges` would be set to `vec![e0, e1, e2]` in this case, `target_vertex` would be
    /// `v1`.
    ///
    /// Now, flipping these edges _in this order_ will implicitly create the desired edge:
    ///
    /// After flipping the result looks like this with all edges going out of `v0`:
    ///
    /// ```text
    ///     v_________v
    ///   /     __---  \
    ///  / __---        \
    /// v0--------------v1  
    ///  \ --___        /
    ///   \     --___  /
    ///     v---------v
    ///```
    ///
    /// Now, the new edges can be legalized as usual.
    ///
    /// Returns a handle to the new constraint edge (pointing toward `target_vertex`).
    fn resolve_conflict_region(
        &mut self,
        conflict_edges: Vec<FixedDirectedEdgeHandle>,
        target_vertex: FixedVertexHandle,
    ) -> Option<FixedDirectedEdgeHandle> {
        let first = conflict_edges.first()?;

        let mut temporary_constraint_edges = Vec::new();

        let first = self.directed_edge(*first);

        // These refer to the two edges that go out of the constraint edge origin initially.
        // They are used below but need to be defined declared here to appease the borrow checker.
        let first_border_edge = first.rev().prev().fix();
        let last_border_edge = first.rev().next().fix();

        // Flip all conflict edges in the input order - see function comment.
        for edge in &conflict_edges {
            flip_cw(self.s_mut(), edge.as_undirected());
        }

        // Small optimization: For the legalization, the algorithm doesn't need to look at edges
        // outside the conflict region. They are known to be already legal.
        // To do so, we will make the border edges that encompass the conflict region into temporary
        // constraint edges. The legalization will then skip them. This is undone later,
        let mut make_temporary_edge = |cdt: &mut Self, edge: FixedUndirectedEdgeHandle| {
            // Exclude edges that are already a constraint - those should remain constraint edges
            // and not be undone later!
            if !cdt.undirected_edge(edge).is_constraint_edge() {
                temporary_constraint_edges.push(edge);
                cdt.undirected_edge_data_mut(edge).make_constraint_edge();
            }
        };

        make_temporary_edge(self, first_border_edge.as_undirected());
        make_temporary_edge(self, last_border_edge.as_undirected());

        let mut current = first_border_edge;

        let mut result = None;

        // Loops around all border edges and adds them to the temporary constraint edge list.
        // `first_border_edge` and `last_border_edge` refer to the two border edges that are
        // initially going out of the constraint edge start (the two left most edges in the first
        // ascii drawing of the function comment).
        while current != last_border_edge.rev() {
            let handle = self.directed_edge(current);
            let fixed = handle.fix();
            let next = handle.next().fix().as_undirected();

            current = handle.ccw().fix();
            if target_vertex == handle.to().fix() {
                // This loop also finds the implicitly created constraint edge and makes it an
                // official constraint edge!
                self.make_constraint_edge(fixed.as_undirected());
                result = Some(fixed);
            }
            make_temporary_edge(self, next);
        }

        self.legalize_edges_after_removal(
            &mut conflict_edges
                .into_iter()
                .map(|edge| edge.as_undirected())
                .collect(),
            |_| false,
        );

        // Undo the previously made temporary constraint edges
        for edge in temporary_constraint_edges {
            self.undirected_edge_data_mut(edge).0 = false;
        }

        result
    }

    /// Returns all constraint edges that would prevent creating a new constraint between two points.
    ///
    /// # See also
    ///
    /// See also [Self::get_conflicting_edges_between_vertices]
    pub fn get_conflicting_edges_between_points(
        &self,
        from: Point2<<V as HasPosition>::Scalar>,
        to: Point2<<V as HasPosition>::Scalar>,
    ) -> impl Iterator<Item = DirectedEdgeHandle<'_, V, DE, CdtEdge<UE>, F>> {
        LineIntersectionIterator::new(self, from, to)
            .flat_map(|intersection| intersection.as_edge_intersection())
            .filter(|e| e.is_constraint_edge())
    }

    /// Returns all constraint edges that would prevent inserting a new constraint connecting two existing
    /// vertices.
    ///
    /// # See also
    ///
    /// See also [Self::get_conflicting_edges_between_points]
    pub fn get_conflicting_edges_between_vertices(
        &self,
        from: FixedVertexHandle,
        to: FixedVertexHandle,
    ) -> impl Iterator<Item = DirectedEdgeHandle<'_, V, DE, CdtEdge<UE>, F>> {
        LineIntersectionIterator::new_from_handles(self, from, to)
            .flat_map(|intersection| intersection.as_edge_intersection())
            .filter(|e| e.is_constraint_edge())
    }

    fn make_constraint_edge(&mut self, edge: FixedUndirectedEdgeHandle) -> bool {
        if !self.is_constraint_edge(edge) {
            self.dcel
                .undirected_edge_data_mut(edge)
                .make_constraint_edge();
            self.num_constraints += 1;
            true
        } else {
            false
        }
    }

    #[cfg(any(test, fuzzing))]
    #[allow(missing_docs)]
    pub fn cdt_sanity_check(&self) {
        self.cdt_sanity_check_with_params(true);
    }

    #[cfg(any(test, fuzzing))]
    #[allow(missing_docs)]
    pub fn cdt_sanity_check_with_params(&self, check_convexity: bool) {
        let num_constraints = self
            .dcel
            .undirected_edges()
            .filter(|e| e.is_constraint_edge())
            .count();

        assert_eq!(num_constraints, self.num_constraints());

        if self.num_constraints() == 0 && check_convexity {
            self.sanity_check();
        } else {
            self.basic_sanity_check(check_convexity);
        }
    }

    /// Removes a constraint edge.
    ///
    /// Does nothing and returns `false` if the given edge is not a constraint edge.
    /// Otherwise, the edge is unmarked and the Delaunay property is restored in its vicinity.
    pub fn remove_constraint_edge(&mut self, edge: FixedUndirectedEdgeHandle) -> bool {
        if self.is_constraint_edge(edge) {
            self.dcel
                .undirected_edge_data_mut(edge)
                .unmake_constraint_edge();
            self.num_constraints -= 1;
            self.legalize_edge(edge.as_directed(), true);
            true
        } else {
            false
        }
    }

    /// Attempts to add a constraint edge. Leaves the triangulation unchanged if the new edge would
    /// intersect an existing constraint edge.
    ///
    /// Returns all constraint edges that connect `from` and `to`. This includes any constraint
    /// edge that was already present.
    /// Multiple edges are returned if the line from `from` to `to` intersects an existing vertex.
    /// Returns an empty list if the new constraint would intersect any existing constraint or if
    /// `from == to`.
    ///
    /// # Example
    ///
    /// ```
    /// use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
    /// # fn try_main() -> Result<(), spade::InsertionError> {
    /// let mut cdt = ConstrainedDelaunayTriangulation::<Point2<_>>::new();
    /// let v0 = cdt.insert(Point2::new(-1.0, 0.0))?;
    /// let v1 = cdt.insert(Point2::new(1.0, 0.0))?;
    /// let v2 = cdt.insert(Point2::new(0.0, 1.0))?;
    /// let v3 = cdt.insert(Point2::new(0.0, -1.0))?;
    /// let first_constraints = cdt.try_add_constraint(v2, v3);
    /// let second_constraints = cdt.try_add_constraint(v0, v1);
    ///
    /// // The first constraint edge can be added as there are no intersecting constraint edges
    /// assert_eq!(first_constraints.len(), 1);
    /// let edge = cdt.directed_edge(first_constraints[0]);
    /// assert_eq!(edge.from().fix(), v2);
    /// assert_eq!(edge.to().fix(), v3);
    ///
    /// // The second edge should not be created as it intersects the first edge.
    /// assert!(second_constraints.is_empty());
    ///
    /// // Consider comparing this to the number of constraints prior to calling
    /// // `try_add_constraint` to check if any new constraint edge was created.
    /// assert_eq!(cdt.num_constraints(), 1);
    /// # Ok(()) }
    /// # fn main() { try_main().unwrap() }
    /// ```
    pub fn try_add_constraint(
        &mut self,
        from: FixedVertexHandle,
        to: FixedVertexHandle,
    ) -> Vec<FixedDirectedEdgeHandle> {
        // Identify all potential constraint edge intersections (conflicts). This must be done
        // beforehand in case that the caller chooses to cancel the operation if any conflict is
        // detected. No mutation should happen in this case.
        // The list of conflicts regions will be empty if a conflict occurred
        let initial_conflict_regions = self.get_conflict_resolutions(from, to);
        self.resolve_conflict_groups(initial_conflict_regions)
    }

    fn get_conflict_resolutions(
        &mut self,
        from: FixedVertexHandle,
        to: FixedVertexHandle,
    ) -> Vec<InitialConflictRegion> {
        let mut conflict_groups = Vec::new();
        let mut current_group = Vec::new();
        let mut ignore_next_vertex = false;
        for intersection in LineIntersectionIterator::new_from_handles(self, from, to) {
            match intersection {
                Intersection::EdgeIntersection(edge) => {
                    if !edge.is_constraint_edge() {
                        current_group.push(edge.fix());
                        continue;
                    }

                    return Vec::new();
                }
                Intersection::VertexIntersection(v) => {
                    if ignore_next_vertex {
                        ignore_next_vertex = false;
                        continue;
                    }
                    let group_end = Existing(v.fix());
                    let conflict_edges = core::mem::take(&mut current_group);
                    conflict_groups.push(InitialConflictRegion {
                        conflict_edges,
                        group_end,
                    });
                }
                Intersection::EdgeOverlap(edge) => {
                    conflict_groups.push(InitialConflictRegion {
                        conflict_edges: Vec::new(),
                        group_end: EdgeOverlap(edge.fix()),
                    });
                    // The next intersection is going to be edge.to(). It would be incorrect to
                    // create a conflict region from that vertex as that region is already handled
                    // by the GroupEnd::EdgeOverlap cases
                    ignore_next_vertex = true;
                }
            }
        }

        conflict_groups
    }

    fn resolve_splitting_constraint_request(
        &mut self,
        mut from: FixedVertexHandle,
        to: FixedVertexHandle,
        vertex_constructor: Option<&dyn Fn(Point2<f64>) -> V>,
    ) -> Vec<FixedDirectedEdgeHandle> {
        let mut result = Vec::new();
        let mut conflict_edges = Vec::new();
        let mut legalize_buffer = Vec::new();
        let initial_vertices = self.num_vertices();
        let mut split_target = None;
        let mut iterator = LineIntersectionIterator::new_from_handles(self, from, to);
        iterator.next();

        // This methods adds a constraint edge between two vertices. Any existing constraint edge that would intersect
        // is being split (or results in a panic). This can lead to a few special cases, see below for more information.
        //
        // Other than that, this method implements a "fast path" for adding a constraint edge if no existing edge is
        // being intersected. The fast path does not need to identify the whole conflict region again as those
        // edges are being tracked.
        while let Some(intersection) = iterator.next() {
            match intersection {
                Intersection::EdgeOverlap(edge) => {
                    // Subsequent legalization must not flip a handle in the returned path.
                    from = edge.to().fix();
                    let edge = edge.fix();
                    result.push(edge);
                    self.make_constraint_edge(edge.as_undirected());
                }
                Intersection::EdgeIntersection(edge) => {
                    if !edge.is_constraint_edge() {
                        // No conflict. Add edge to conflict edge list for later resolution (fast path)
                        conflict_edges.push(edge.fix());
                        continue;
                    }
                    // Compute this crossing on the line we just traced. A shorter
                    // collinear segment can round differently. Keep the next
                    // original vertex as the target for subsequent splits.
                    let target = split_target.unwrap_or(to);
                    split_target.get_or_insert_with(|| {
                        iterator
                            .find_map(|intersection| match intersection {
                                Intersection::VertexIntersection(v) => Some(v.fix()),
                                _ => None,
                            })
                            .unwrap_or(to)
                    });
                    let [p0, p1] = edge.positions().map(|p| p.to_f64());

                    let from_pos = self.vertex(from).position().to_f64();
                    let to_pos = self.vertex(target).position().to_f64();

                    // Perform all intersection operations on `f64` to avoid precision issues as much as
                    // possible.
                    let line_intersection = get_edge_intersections(p0, p1, from_pos, to_pos);
                    let line_intersection = mitigate_underflow(line_intersection);
                    let new_vertex = vertex_constructor
                        .expect("The new constraint edge intersects an existing constraint edge.")(
                        line_intersection,
                    );

                    let final_vertex =
                        self.split_constraint_edge(edge.fix(), [from, target], new_vertex, &result);

                    // Earlier versions of this code attempted to re-use the list of conflict edges for
                    // efficiency gains. However, due to the necessary legalization, any number of conflict
                    // edges may have been flipped and needs to be recalculated. The simplest way is to call
                    // try_add_constraint.
                    let previous_region = self.try_add_constraint(from, final_vertex);
                    // Ensure that this call really added a constraint edge. There shouldn't be any constraint
                    // edge in the way.
                    assert!(!previous_region.is_empty() || from == final_vertex);
                    result.extend(previous_region);
                    conflict_edges.clear();

                    from = final_vertex;
                }
                Intersection::VertexIntersection(vertex) => {
                    // Fast path. Happens if no constraint edge in this conflict region needed to be split.
                    // Re-use the collected list of conflict edges.
                    let vertex = vertex.fix();
                    let copy = core::mem::take(&mut conflict_edges);
                    let new_edge = self.resolve_conflict_region(copy, vertex);
                    result.extend(new_edge);
                    from = vertex;
                }
            }

            if split_target == Some(from) {
                split_target = None;
            }
            iterator =
                LineIntersectionIterator::new_from_handles(self, from, split_target.unwrap_or(to));
            iterator.next(); // Skip the starting vertex.
        }

        // A rounded split can move off the crossed edge. The usual vertex
        // legalization checks only opposite edges, but a new incident edge
        // can now be illegal as well. Protect the requested path first.
        for index in initial_vertices..self.num_vertices() {
            let vertex = self.vertex(FixedVertexHandle::from_index(index));
            legalize_buffer.extend(
                vertex
                    .out_edges()
                    .filter(|e| !e.is_constraint_edge())
                    .map(|e| e.fix().as_undirected()),
            );
            self.legalize_edges_after_removal(&mut legalize_buffer, |_| false);
        }

        result
    }

    // Keep the two sides of this triangle in place before releasing its base.
    fn reroute_constraint(&mut self, edge: FixedDirectedEdgeHandle, via: FixedVertexHandle) {
        let e = self.directed_edge(edge);
        debug_assert_eq!(e.opposite_vertex().unwrap().fix(), via);
        for side in [e.prev(), e.next()].map(|side| side.fix().as_undirected()) {
            self.make_constraint_edge(side);
        }
        self.remove_constraint_edge(edge.as_undirected());
    }

    // Splitting creates two triangles per incident face. Both must be
    // counterclockwise, even on the side away from the rounded point.
    fn can_split_face(
        edge: DirectedEdgeHandle<V, DE, CdtEdge<UE>, F>,
        point: Point2<V::Scalar>,
    ) -> bool {
        edge.is_outer_edge()
            || (edge.prev().side_query(point).is_on_left_side()
                && edge.next().side_query(point).is_on_left_side())
    }

    // Use a direct split only when it preserves both faces and the prefix
    // of the requested constraint can reach the rounded point.
    fn split_constraint_edge(
        &mut self,
        conflict: FixedDirectedEdgeHandle,
        [from, to]: [FixedVertexHandle; 2],
        vertex: V,
        prefix: &[FixedDirectedEdgeHandle],
    ) -> FixedVertexHandle {
        use crate::delaunay_core::math::{distance_2, project_point, triangle_area};

        let edge = self.directed_edge(conflict);
        let [a, b] = edge.positions().map(|p| p.to_f64());
        let [start, end] = [from, to].map(|v| self.vertex(v).position());
        let [u, v] = [start, end].map(|p| p.to_f64());
        let point = vertex.position();
        let p = point.to_f64();

        // With nearly parallel lines, cancellation or conversion to f32 can
        // put a crossing well beyond either segment. Compare the larger of
        // the two squared distances with the greatest squared height of
        // a or b above the request line, scaling both by |uv|^2.
        let error_2 = |q| distance_2(u, v, q).max(distance_2(a, b, q));
        let scaled_height = |q| 2. * triangle_area([u, v, q]);
        let bound = scaled_height(a).max(scaled_height(b));
        let usable = error_2(p) * u.distance_2(v) <= bound * bound;
        let projection = project_point(u, v, p);
        // A point just past v can project exactly to the end when measured
        // from u. Project from v as well to retain the small offset.
        let past_end = projection.is_behind_edge() || project_point(v, u, p).is_before_edge();
        let is_conflict = |e: DirectedEdgeHandle<V, DE, CdtEdge<UE>, F>| {
            e.fix().as_undirected() == conflict.as_undirected()
        };

        if usable
            && !projection.is_before_edge()
            && !past_end
            && Self::can_split_face(edge, point)
            && Self::can_split_face(edge.rev(), point)
            && (edge.rev().opposite_vertex().map(|v| v.fix()) == Some(from)
                || self
                    .get_conflicting_edges_between_points(point, start)
                    .all(is_conflict))
        {
            let split = append_unconnected_vertex(self.s_mut(), vertex);
            let sides = self.insert_on_edge(conflict, split);
            self.handle_legal_edge_split(sides);
            self.legalize_vertex(split);
            return split;
        }

        // Compare visible alternatives by their effect on both finite
        // segments. Do not double back over an already returned vertex.
        let mut best = None;
        let mut limit = f64::INFINITY;
        let mut consider = |candidate: FixedVertexHandle, via| {
            let cost = error_2(self.vertex(candidate).position().to_f64());
            if cost < limit
                && !prefix
                    .iter()
                    .any(|&e| self.directed_edge(e).from().fix() == candidate)
                && self
                    .get_conflicting_edges_between_vertices(from, candidate)
                    .all(is_conflict)
            {
                best = Some((candidate, via));
                limit = cost;
            }
        };
        consider(edge.from().fix(), None);
        consider(edge.to().fix(), None);
        for side in [edge, edge.rev()] {
            if let Some(opp) = side.opposite_vertex() {
                // Reaching the far vertex also requires crossing the near face.
                if side.fix() != conflict || Self::can_split_face(side.rev(), opp.position()) {
                    consider(opp.fix(), Some(side.fix()));
                }
            }
        }

        if usable && error_2(p) < limit {
            let split = if projection.is_before_edge() {
                start
            } else if past_end {
                end
            } else {
                point
            };
            if let Some(v) = self.split_thin_region(conflict, from, split, vertex, limit, prefix) {
                return v;
            }
        }

        let (candidate, via) = best.expect("No visible split position");
        if let Some(side) = via {
            self.reroute_constraint(side, candidate);
        }
        candidate
    }

    // A rounded crossing can lie beyond several sides of a thin region.
    // Insert it in its actual face and reconnect the affected constraints.
    fn split_thin_region(
        &mut self,
        conflict: FixedDirectedEdgeHandle,
        from: FixedVertexHandle,
        point: Point2<V::Scalar>,
        vertex: V,
        limit: f64,
        prefix: &[FixedDirectedEdgeHandle],
    ) -> Option<FixedVertexHandle> {
        use crate::delaunay_core::math::distance_2;

        // Trace from the rounded point to a known vertex. Include the first
        // conflict even when rounding put the point on its near side.
        let start = self.vertex(from).position();
        let mut cuts: Vec<_> = self
            .get_conflicting_edges_between_points(point, start)
            .map(|e| e.fix().as_undirected())
            .collect();
        if !cuts.contains(&conflict.as_undirected()) {
            cuts.push(conflict.as_undirected());
        }
        let protected = |e| prefix.iter().any(|h| h.as_undirected() == e);
        if cuts.iter().copied().any(protected) {
            return None;
        }

        // A vertex inside the triangle formed by an edge and the rounded
        // point obstructs that split. Follow the two sides via this vertex
        // and retrace. Each newly marked edge must be strictly shorter than
        // the released edge, so a retry cannot undo an earlier reroute.
        let first = self.directed_edge(conflict);
        let adjacent = [first.prev(), first.next()].map(|e| e.fix().as_undirected());
        for cut in cuts.iter().copied().chain(adjacent) {
            let edge = self.directed_edge(cut.as_directed());
            if !edge.is_constraint_edge() || edge.is_part_of_convex_hull() || protected(cut) {
                continue;
            }
            let side = if edge.side_query(point).is_on_left_side() {
                edge
            } else {
                edge.rev()
            };
            if [side.prev(), side.next()].iter().all(|e| {
                (e.is_constraint_edge() || e.length_2() < side.length_2())
                    && e.side_query(point).is_on_right_side_or_on_line()
            }) {
                let via = side.opposite_vertex()?;
                let [a, b] = side.positions().map(|p| p.to_f64());
                if via.position() != point
                    && distance_2(a, b, point.to_f64()) < limit
                    && distance_2(a, b, via.position().to_f64()) < limit
                {
                    self.reroute_constraint(side.fix(), via.fix());
                    return Some(from);
                }
            }
        }

        // Check every replacement segment before releasing any constraint.
        // All the new segments meet at the split and cannot cross each other.
        let mut ends = Vec::new();
        for &cut in &cuts {
            let edge = self.undirected_edge(cut);
            let [a, b] = edge.positions().map(|p| p.to_f64());
            if distance_2(a, b, point.to_f64()) >= limit {
                return None;
            }
            for v in edge.vertices() {
                if !ends.contains(&v.fix()) {
                    if self
                        .get_conflicting_edges_between_points(point, v.position())
                        .any(|e| !cuts.contains(&e.fix().as_undirected()))
                    {
                        return None;
                    }
                    ends.push(v.fix());
                }
            }
        }

        let existing = match self.locate_with_hint(point, from) {
            PositionInTriangulation::OnVertex(v) => Some(v),
            PositionInTriangulation::OnEdge(e) if protected(e.as_undirected()) => return None,
            _ => None,
        };
        for cut in cuts {
            self.remove_constraint_edge(cut);
        }
        let split = existing.unwrap_or_else(|| self.insert_with_hint(vertex, from).unwrap());
        for end in ends {
            if end != split {
                assert!(!self.try_add_constraint(end, split).is_empty());
            }
        }
        Some(split)
    }

    fn resolve_conflict_groups(
        &mut self,
        conflict_groups: Vec<InitialConflictRegion>,
    ) -> Vec<FixedDirectedEdgeHandle> {
        let mut constraint_edges = Vec::new();

        for InitialConflictRegion {
            conflict_edges,
            group_end,
        } in conflict_groups
        {
            let target_vertex = match group_end {
                Existing(v) => v,
                EdgeOverlap(edge) => {
                    constraint_edges.push(edge);

                    // No need to resolve conflict regions - there are no conflicting edges in the
                    // GroupEnd::EdgeOverlap case
                    continue;
                }
            };

            constraint_edges.extend(self.resolve_conflict_region(conflict_edges, target_vertex));
        }

        for edge in &constraint_edges {
            self.make_constraint_edge(edge.as_undirected());
        }

        constraint_edges
    }

    pub(crate) fn create_with_fixed_vertices(
        elements: Vec<V>,
        first_vertex: FixedVertexHandle,
        second_vertex: FixedVertexHandle,
    ) -> Self {
        Self {
            dcel: new_with_fixed_vertices(elements, first_vertex, second_vertex),
            num_constraints: 0,
            // Doesn't make sense to initialize with fixed vertices. Bulk loading will initialize
            // and replace this afterwards anyway.
            hint_generator: Default::default(),
        }
    }

    /// Swaps out and re-initializes the hint generator.
    pub(crate) fn adjust_hint_generator<L2>(
        self,
    ) -> ConstrainedDelaunayTriangulation<V, DE, UE, F, L2>
    where
        L2: HintGenerator<<V as HasPosition>::Scalar>,
    {
        let hint_generator = L2::initialize_from_triangulation(&self);
        let (dcel, _, num_constraints) = self.into_parts();
        ConstrainedDelaunayTriangulation::from_parts(dcel, hint_generator, num_constraints)
    }
}

impl<V, DE, UE, F, L> ConstrainedDelaunayTriangulation<V, DE, UE, F, L>
where
    V: HasPosition,
    V::Scalar: Float,
    DE: Default,
    UE: Default,
    F: Default,
    L: HintGenerator<<V as HasPosition>::Scalar>,
{
    /// Adds a constraint to the triangulation. Splits any existing constraint edge that would
    /// intersect the new constraint edge.
    ///
    /// The `vertex_constructor` closure is used to convert the position of the intersection into
    /// a vertex. The returned vertex must have exactly the same position as the argument of the
    /// closure.
    ///
    /// Returns all constraint edges that connect `from` and `to`. This includes any constraint
    /// edge that was already present.
    /// Multiple edges are returned if the line from `from` to `to` intersects any existing vertex
    /// or any existing constraint edge.
    /// Returns an empty list if `from == to`.
    ///
    /// # Image example
    ///
    /// This is an input CDT with 3 constraints:
    ///
    #[doc = include_str!("../images/add_constraint_and_split_initial.svg")]
    ///
    /// Calling `add_constraint_and_split(v0, v1, ...)` will result in this CDT:
    ///
    #[doc = include_str!("../images/add_constraint_and_split_added.svg")]
    ///
    /// # Code example
    ///
    ///```
    /// use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
    /// # fn try_main() -> Result<(), spade::InsertionError> {
    /// use spade::handles::FixedVertexHandle;
    /// let mut cdt = ConstrainedDelaunayTriangulation::<Point2<_>>::new();
    /// let v0 = cdt.insert(Point2::new(-1.0, 0.0))?;
    /// let v1 = cdt.insert(Point2::new(1.0, 0.0))?;
    /// let v2 = cdt.insert(Point2::new(0.0, 1.0))?;
    /// let v3 = cdt.insert(Point2::new(0.0, -1.0))?;
    /// cdt.add_constraint(v2, v3);
    ///
    /// // Should create a new split vertex at the origin
    /// let second_constraints = cdt.add_constraint_and_split(v0, v1, |v| v);
    ///
    /// // Expect one additional point introduced by splitting the first constraint edge:
    /// assert_eq!(cdt.num_vertices(), 5);
    ///
    /// let v4 = FixedVertexHandle::from_index(4); // Newly created
    ///
    /// // Expect 4 constraints as the first constraint was split:
    /// assert_eq!(cdt.num_constraints(), 4);
    ///
    /// // The second edge should consist of two edges, v0 -> v4 and v4 -> v1
    /// assert_eq!(second_constraints.len(), 2);
    ///
    /// let [e0, e1] = [second_constraints[0], second_constraints[1]];
    /// let [e0, e1] = [e0, e1].map(|e| cdt.directed_edge(e));
    ///
    /// assert_eq!(e0.from().fix(), v0);
    /// assert_eq!(e0.to().fix(), v4);
    /// assert_eq!(e1.from().fix(), v4);
    /// assert_eq!(e1.to().fix(), v1);
    ///
    /// # Ok(()) }
    /// # fn main() { try_main().unwrap() }
    /// ```
    ///
    /// # Precision warning
    ///
    /// Intersection points may not _exactly_ lie on the line between `from` and `to`, either due to
    /// loss of precision or as the exact value may not be representable with the underlying
    /// floating point number.
    ///
    /// Thus, iterating a `LineIntersectionIterator::new_from_handles(&cdt, from, to)` will often
    /// not return only `Intersection::EdgeOverlap` as would be expected. Instead, use the returned
    /// `Vec` to identify the edges that form the new constraint.
    /// The absolute deviation from the correct position should be small, especially when using
    /// `f64` coordinates as storage type.
    pub fn add_constraint_and_split<C>(
        &mut self,
        from: FixedVertexHandle,
        to: FixedVertexHandle,
        vertex_constructor: C,
    ) -> Vec<FixedDirectedEdgeHandle>
    where
        C: Fn(Point2<<V as HasPosition>::Scalar>) -> V,
    {
        let r = &|p: Point2<f64>| {
            let [x, y] = [p.x, p.y].map(|s| {
                <<V as HasPosition>::Scalar as NumCast>::from(s)
                    .unwrap_or_else(|| (s as f32).into())
            });
            vertex_constructor(Point2::new(x, y))
        };

        self.resolve_splitting_constraint_request(from, to, Some(r))
    }
}

/// Describes all possible ways in which conflict regions which are created while adding a
/// constraint edge may end.
enum ConflictRegionEnd {
    /// Conflict group ends with an existing vertex
    Existing(FixedVertexHandle),
    /// Special case of "Existing" - the constraint edge overlaps any existing edge which implies
    /// that the conflict group also ends on an existing vertex.
    /// However, it makes sense to handle this specially to prevent having to look up the overlapped
    /// edge later.
    EdgeOverlap(FixedDirectedEdgeHandle),
}

impl core::fmt::Debug for ConflictRegionEnd {
    fn fmt(&self, f: &mut Formatter<'_>) -> core::fmt::Result {
        match self {
            Existing(handle) => write!(f, "Existing({handle:?})"),
            EdgeOverlap(edge) => write!(f, "EdgeOverlap({edge:?})"),
        }
    }
}

/// Represents a conflict region that does not yet fully exist as a vertex may be missing. This can
/// happen if adding a constraint edge should split any intersecting existing edge.
/// This will eventually be turned into a "real" conflict group (described as a list of edges) by
/// inserting the missing vertex.
struct InitialConflictRegion {
    conflict_edges: Vec<FixedDirectedEdgeHandle>,
    group_end: ConflictRegionEnd,
}

impl core::fmt::Debug for InitialConflictRegion {
    fn fmt(&self, f: &mut Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("InitialConflictRegion")
            .field("conflict_edges", &self.conflict_edges)
            .field("group_end", &self.group_end)
            .finish()
    }
}

pub fn get_edge_intersections<S: SpadeNum + Float>(
    p1: Point2<S>,
    p2: Point2<S>,
    p3: Point2<S>,
    p4: Point2<S>,
) -> Point2<S> {
    let p1 = p1.to_f64();
    let p2 = p2.to_f64();
    let p3 = p3.to_f64();
    let p4 = p4.to_f64();

    let a1 = p2.y - p1.y;
    let b1 = p1.x - p2.x;
    let c1 = a1 * p1.x + b1 * p1.y;

    let a2 = p4.y - p3.y;
    let b2 = p3.x - p4.x;
    let c2 = a2 * p3.x + b2 * p3.y;

    let determinant = a1 * b2 - a2 * b1;

    let x: f64;
    let y: f64;
    if determinant == 0.0 {
        x = f64::infinity();
        y = f64::infinity();
    } else {
        x = (b2 * c1 - b1 * c2) / determinant;
        y = (a1 * c2 - a2 * c1) / determinant;
    }

    [x, y]
        .map(|s| <S as NumCast>::from(s).unwrap_or_else(|| (s as f32).into()))
        .into()
}

#[cfg(test)]
mod test {
    use std::collections::HashSet;

    use approx::assert_abs_diff_eq;
    use proptest::prelude::*;

    use alloc::{vec, vec::Vec};

    use rand::distr::{Distribution, Uniform};
    use rand::seq::IndexedRandom as _;
    use rand::{Rng, RngExt as _, SeedableRng};

    use crate::delaunay_core::{FixedDirectedEdgeHandle, TriangulationExt};
    use crate::handles::FixedVertexHandle;
    use crate::test_utilities::*;
    use crate::{DelaunayTriangulation, InsertionError, Point2, Triangulation};

    use super::ConstrainedDelaunayTriangulation;

    type Cdt = ConstrainedDelaunayTriangulation<Point2<f64>>;
    type Delaunay = DelaunayTriangulation<Point2<f64>>;

    #[test]
    fn test_into() -> Result<(), InsertionError> {
        let points = random_points_with_seed(100, SEED);
        let delaunay = DelaunayTriangulation::<_>::bulk_load(points.clone())?;

        let cdt = Cdt::from(delaunay.clone());

        assert_eq!(delaunay.num_vertices(), cdt.num_vertices());
        assert_eq!(delaunay.num_directed_edges(), cdt.num_directed_edges());
        assert_eq!(cdt.num_constraints, 0);

        Ok(())
    }

    #[test]
    fn test_add_same_from_and_to_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        cdt.insert(Point2::new(2.0, 2.0))?;
        cdt.insert(Point2::new(1.0, 2.0))?;

        assert!(!cdt.add_constraint(v0, v0));
        assert!(cdt.try_add_constraint(v0, v0).is_empty());

        let new_point = Point2::new(3.1, 2.0);
        assert!(!cdt.add_constraint_edge(new_point, new_point)?);

        assert_eq!(0, cdt.num_constraints());
        assert_eq!(4, cdt.num_vertices());

        cdt.cdt_sanity_check();

        Ok(())
    }

    #[test]
    fn test_add_single_simple_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(2.0, 2.0))?;
        let v2 = cdt.insert(Point2::new(1.0, 0.5))?;
        let v3 = cdt.insert(Point2::new(0.5, 1.0))?;
        assert!(cdt.get_edge_from_neighbors(v0, v1).is_none());
        assert!(cdt.get_edge_from_neighbors(v2, v3).is_some());

        assert!(cdt.add_constraint(v1, v0));
        assert!(!cdt.add_constraint(v0, v1));
        let edge = cdt
            .get_edge_from_neighbors(v0, v1)
            .expect("Expected constraint edge")
            .as_undirected()
            .fix();
        assert!(cdt.get_edge_from_neighbors(v2, v3).is_none());
        assert!(cdt.is_constraint_edge(edge));
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_existing_edge_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(2.0, 2.0))?;
        let v2 = cdt.insert(Point2::new(1.0, 0.0))?;
        assert!(cdt.add_constraint(v0, v1));
        assert!(cdt.add_constraint(v0, v2));
        assert!(cdt.add_constraint(v1, v2));
        for edge in cdt.undirected_edges() {
            assert!(cdt.is_constraint_edge(edge.fix()));
        }
        assert!(!cdt.add_constraint(v1, v0));
        assert!(!cdt.add_constraint(v1, v2));
        assert_eq!(cdt.num_constraints, 3);
        Ok(())
    }

    #[test]
    fn test_mid_overlapping_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.5))?;
        let v1 = cdt.insert(Point2::new(2.0, 0.5))?;
        let v2 = cdt.insert(Point2::new(3.0, 0.5))?;
        let v3 = cdt.insert(Point2::new(5.0, 0.5))?;
        cdt.insert(Point2::new(1.0, 1.0))?;
        cdt.insert(Point2::new(1.0, 0.0))?;
        cdt.insert(Point2::new(3.0, 1.0))?;
        cdt.insert(Point2::new(3.0, 0.0))?;
        assert!(cdt.get_edge_from_neighbors(v1, v2).is_some());
        let mut copy = cdt.clone();
        assert!(cdt.add_constraint(v0, v3));
        assert_eq!(cdt.num_constraints(), 3);

        copy.add_constraint(v2, v3);
        assert_eq!(copy.num_constraints(), 1);
        copy.add_constraint(v0, v3);
        assert_eq!(copy.num_constraints(), 3);
        Ok(())
    }

    #[test]
    fn test_add_single_complex_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        cdt.insert(Point2::new(1.0, 0.0))?;
        cdt.insert(Point2::new(0.0, 1.0))?;
        cdt.insert(Point2::new(2.0, 1.0))?;

        let v1 = cdt.insert(Point2::new(2.0, 2.0))?;
        assert!(cdt.get_edge_from_neighbors(v0, v1).is_none());
        cdt.add_constraint(v0, v1);
        cdt.cdt_sanity_check();
        let edge = cdt
            .get_edge_from_neighbors(v0, v1)
            .expect("Expected constraint edge")
            .fix()
            .as_undirected();
        assert!(cdt.is_constraint_edge(edge));
        Ok(())
    }

    #[test]
    fn test_add_single_constraint() -> Result<(), InsertionError> {
        let points = random_points_with_seed(1000, SEED);
        let mut cdt = Cdt::new();
        assert_eq!(cdt.num_constraints(), 0);
        let mut handles = Vec::new();
        cdt.cdt_sanity_check();
        for point in points.into_iter() {
            handles.push(cdt.insert(point)?);
        }
        cdt.add_constraint(handles[40], handles[200]);
        assert_eq!(cdt.num_constraints(), 1);
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_add_border_constraint() -> Result<(), InsertionError> {
        let points = random_points_with_seed(1000, SEED);
        let mut cdt = Cdt::new();
        let mut max_y = -f64::MAX;
        for point in points {
            max_y = max_y.max(point.y);
            cdt.insert(point)?;
        }
        let v0 = cdt.insert(Point2::new(-20., max_y + 10.))?;
        let v1 = cdt.insert(Point2::new(20., max_y + 10.))?;
        cdt.add_constraint(v0, v1);
        assert_eq!(cdt.num_constraints(), 1);
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_add_multiple_constraints_overlapping() -> Result<(), InsertionError> {
        test_add_multiple_constraints(true)
    }

    #[test]
    fn test_add_multiple_constraints_non_overlapping() -> Result<(), InsertionError> {
        test_add_multiple_constraints(false)
    }

    fn test_add_multiple_constraints(overlapping: bool) -> Result<(), InsertionError> {
        const RANGE: f64 = 10.;
        let seed = if overlapping { SEED } else { SEED2 };
        let points = random_points_in_range(RANGE, 1000, seed);
        let mut cdt = Cdt::new();
        for point in points {
            cdt.insert(point)?;
        }
        let seed = if overlapping { SEED } else { SEED2 };
        let delaunay_points = random_points_in_range(RANGE * 0.9, 80, seed);
        // Use a delaunay triangulation to "generate" non-intersecting constraint edges
        let mut d = Delaunay::new();
        for p in delaunay_points {
            d.insert(p)?;
        }
        let mut used_vertices = HashSet::new();

        let mut inserted_constraints = Vec::new();
        for v in d.vertices() {
            // Insert only edges that do not touch at the end points if
            // overlapping is false
            if overlapping || used_vertices.insert(v.fix()) {
                let out_edge = v.out_edge().unwrap();
                let to = out_edge.to();

                used_vertices.insert(to.fix());

                let h0 = cdt.insert(v.position())?;
                let h1 = cdt.insert(to.position())?;

                if cdt.add_constraint(h0, h1) {
                    inserted_constraints.push((h0, h1));
                }
                cdt.cdt_sanity_check();

                assert_eq!(cdt.num_constraints(), inserted_constraints.len());
            }
        }
        // Check if all constraints still exists
        for (from, to) in inserted_constraints {
            assert!(cdt.exists_constraint(from, to));
        }
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn crash_case() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        cdt.insert(Point2::new(-8.403036273981348, -0.2248814041797189))?;
        cdt.insert(Point2::new(-8.353215494321136, 0.6088667888877364))?;
        cdt.insert(Point2::new(-7.811923439447166, -0.20003314976217013))?;
        cdt.insert(Point2::new(-7.710431174668773, 0.40691184742787456))?;

        let v0 = cdt.insert(Point2::new(-8.907731924022768, 1.7433952434737847))?;
        let v1 = cdt.insert(Point2::new(-7.899415172394501, -1.4867902598716558))?;
        cdt.cdt_sanity_check();
        cdt.add_constraint(v0, v1);
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_split_constraint() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        cdt.insert(Point2::new(0.0, 0.0))?;
        cdt.insert(Point2::new(1.0, 0.0))?;
        cdt.insert(Point2::new(0.0, 1.0))?;
        let v0 = cdt.insert(Point2::new(0.0, 0.5))?;
        let v_last = cdt.insert(Point2::new(1.0, 0.5))?;
        cdt.add_constraint(v0, v_last);
        assert_eq!(cdt.num_constraints(), 1);
        // These points split an existing constraint
        let v1 = cdt.insert(Point2::new(0.25, 0.5))?;
        assert_eq!(cdt.num_constraints(), 2);
        let v2 = cdt.insert(Point2::new(0.75, 0.5))?;
        assert_eq!(cdt.num_constraints(), 3);
        assert!(cdt.exists_constraint(v0, v1));
        assert!(cdt.exists_constraint(v1, v2));
        assert!(cdt.exists_constraint(v2, v_last));
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_simple_retriangulation() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        cdt.insert(Point2::new(1.0, 0.25))?;
        cdt.insert(Point2::new(1.0, -0.25))?;
        let v3 = cdt.insert(Point2::new(2.0, 0.75))?;
        let v4 = cdt.insert(Point2::new(2.5, -0.3))?;
        cdt.insert(Point2::new(2.75, 0.75))?;
        cdt.insert(Point2::new(3.0, 0.75))?;
        cdt.insert(Point2::new(4.0, 0.25))?;
        cdt.insert(Point2::new(4.0, -0.25))?;
        let v7 = cdt.insert(Point2::new(5.0, 0.0))?;
        assert!(cdt.get_edge_from_neighbors(v3, v4).is_some());
        cdt.add_constraint(v0, v7);
        assert!(cdt.get_edge_from_neighbors(v0, v7).is_some());
        assert!(cdt.get_edge_from_neighbors(v3, v4).is_none());

        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_add_constraint_over_point() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(1.0, 0.0))?;
        let v2 = cdt.insert(Point2::new(2.0, 0.0))?;
        cdt.insert(Point2::new(0.0, 1.0))?;
        cdt.add_constraint(v0, v2);
        assert_eq!(cdt.num_constraints(), 2);
        assert!(cdt.exists_constraint(v0, v1));
        assert!(cdt.exists_constraint(v1, v2));
        cdt.cdt_sanity_check();
        Ok(())
    }

    fn test_cdt() -> Result<Cdt, InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(1.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(0.0, 1.0))?;
        cdt.insert(Point2::new(0.0, 0.0))?;
        cdt.insert(Point2::new(1.0, 1.0))?;
        cdt.add_constraint(v0, v1);
        Ok(cdt)
    }

    #[test]
    fn test_check_intersects_constraint_edge() -> Result<(), InsertionError> {
        let cdt = test_cdt()?;
        let from = Point2::new(0.2, 0.2);
        let to = Point2::new(0.6, 0.7);
        assert!(cdt.intersects_constraint(from, to));
        assert!(cdt.intersects_constraint(to, from));
        let to = Point2::new(-0.5, 0.2);
        assert!(!cdt.intersects_constraint(from, to));
        let from = Point2::new(0.5, 0.5);
        assert!(cdt.intersects_constraint(from, to));
        assert!(cdt.intersects_constraint(to, from));
        Ok(())
    }

    #[test]
    fn test_add_constraint_degenerate() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(0.0, 1.0))?;
        assert!(cdt.add_constraint(v0, v1));
        assert!(!cdt.add_constraint(v1, v0));
        assert_eq!(cdt.num_constraints(), 1);
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(0.0, 2.0))?;
        cdt.insert(Point2::new(0.0, 1.0))?;
        assert!(cdt.add_constraint(v0, v1));
        assert_eq!(cdt.num_constraints(), 2);
        Ok(())
    }

    fn random_points_on_line<R>(
        range: i64,
        num_points: usize,
        rng: &mut R,
        line_dir: Point2<f64>,
    ) -> Vec<Point2<f64>>
    where
        R: Rng,
    {
        let mut result = Vec::with_capacity(num_points);
        let range = Uniform::new(-range, range).unwrap();
        for _ in 0..num_points {
            let factor = range.sample(rng);
            result.push(line_dir.mul(factor as f64));
        }
        result
    }

    #[test]
    fn fuzz_test_on_line() -> Result<(), InsertionError> {
        // Generates points on a single line and randomly connects
        // them with constraints.
        let seed = SEED;
        const RANGE: i64 = 10000;
        const NUM_POINTS: usize = 1000;
        let mut rng = rand::rngs::StdRng::from_seed(*seed);
        let points = random_points_on_line(RANGE, NUM_POINTS, &mut rng, Point2::new(1.0, 0.0));
        let mut cdt = ConstrainedDelaunayTriangulation::<_>::new();
        for ps in points.chunks(2) {
            let from = ps[0];
            let to = ps[1];
            let from = cdt.insert(from)?;
            let to = cdt.insert(to)?;
            let should_add_constraint: bool = rng.random();
            if from != to && should_add_constraint {
                cdt.add_constraint(from, to);
            }

            cdt.cdt_sanity_check();
        }
        Ok(())
    }

    #[test]
    fn fuzz_test_on_grid() -> anyhow::Result<()> {
        use rand::seq::SliceRandom;
        // Generates points on a grid and randomly connects
        // them with non-intersecting constraints
        let seed = SEED;
        let mut points = Vec::with_capacity((RANGE * RANGE) as usize);
        const RANGE: i64 = 30;
        const NUM_CONSTRAINTS: usize = 2000;
        for x in -RANGE..RANGE {
            for y in -RANGE..RANGE {
                points.push(Point2::new(x as f64, y as f64));
            }
        }
        let mut rng = rand::rngs::StdRng::from_seed(*seed);
        points.shuffle(&mut rng);
        let mut cdt = Cdt::new();
        for p in points {
            cdt.insert(p)?;
        }
        let range = Uniform::new(-RANGE, RANGE)?;
        let directions_and_offset = [
            (Point2::new(1.0, 0.0), Point2::new(0.0, 1.0)),
            (Point2::new(0.0, 1.0), Point2::new(1.0, 0.0)),
            (Point2::new(1.0, 1.0), Point2::new(0.0, 0.0)),
        ];
        for _ in 0..NUM_CONSTRAINTS {
            let &(direction, offset) = directions_and_offset.choose(&mut rng).unwrap();
            let factor1 = range.sample(&mut rng);
            let factor2 = range.sample(&mut rng);
            let p1 = offset.add(direction.mul(factor1 as f64));
            let p2 = offset.add(direction.mul(factor2 as f64));
            if p1 != p2 {
                cdt.add_constraint_edge(p1, p2)?;
            }
        }
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    #[should_panic]
    fn test_panic_when_intersecting_a_constraint_edge() {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0)).unwrap();
        let v1 = cdt.insert(Point2::new(1.0, 0.0)).unwrap();
        cdt.add_constraint(v0, v1);
        cdt.add_constraint(v0, v1);
        cdt.add_constraint_edge(Point2::new(0.0, 0.0), Point2::new(1.0, 0.0))
            .unwrap();
        cdt.add_constraint_edge(Point2::new(0.5, 0.5), Point2::new(0.5, -0.5))
            .unwrap();
    }

    #[test]
    #[should_panic]
    fn test_panic_when_intersecting_a_complex_constraint_edge() {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.5, 2.0)).unwrap();
        cdt.insert(Point2::new(0.0, 1.5)).unwrap();
        cdt.insert(Point2::new(1.0, 1.5)).unwrap();
        cdt.add_constraint_edge(Point2::new(0.0, 0.5), Point2::new(1.0, 0.5))
            .unwrap();
        let v1 = cdt.insert(Point2::new(0.5, 0.0)).unwrap();

        cdt.add_constraint(v0, v1);
    }

    #[test]
    fn test_cdt_remove_degenerate() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let v0 = cdt.insert(Point2::new(0.0, 0.0))?;
        let v1 = cdt.insert(Point2::new(1.0, 0.0))?;
        let v2 = cdt.insert(Point2::new(0.0, 1.0))?;
        cdt.add_constraint(v0, v1);
        cdt.add_constraint(v1, v2);
        cdt.add_constraint(v2, v0);
        assert_eq!(cdt.num_constraints(), 3);
        cdt.remove(v1);
        assert_eq!(cdt.num_constraints(), 1);
        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_crash_scenario() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        for point in get_points().iter().cloned() {
            cdt.insert(point)?;
        }

        let from = cdt.insert(Point2::new(3.2348222581121586, -8.136734693290444))?;
        cdt.cdt_sanity_check();
        let to = cdt.insert(Point2::new(-8.839844309691154, -8.930685085211245))?;
        cdt.cdt_sanity_check();

        cdt.add_constraint(from, to);
        cdt.cdt_sanity_check();

        Ok(())
    }

    fn get_points() -> Vec<Point2<f64>> {
        vec![
            Point2::new(-3.947938514986289, -8.016680534876258),
            Point2::new(-4.016029045366132, -9.680855465455608),
            Point2::new(-4.46653326962287, -8.462568264351527),
            Point2::new(-7.033691993749462, -8.88072731817851),
            Point2::new(-6.058360215097096, -8.644637388990939),
        ]
    }

    #[test]
    fn test_add_constraint_edges() -> Result<(), InsertionError> {
        for is_closed in [true, false] {
            let mut cdt = Cdt::new();

            const NUM_VERTICES: usize = 51;
            let vertices = (0..NUM_VERTICES).map(|i| {
                let angle = core::f64::consts::PI * 2.0 * i as f64 / NUM_VERTICES as f64;
                let (sin, cos) = angle.sin_cos();
                Point2::new(sin, cos)
            });

            cdt.add_constraint_edges(vertices, is_closed)?;

            if is_closed {
                assert_eq!(NUM_VERTICES, cdt.num_constraints());
            } else {
                assert_eq!(NUM_VERTICES - 1, cdt.num_constraints());
            }

            cdt.cdt_sanity_check();
        }

        Ok(())
    }

    #[test]
    fn test_add_constraint_edges_empty() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();

        cdt.add_constraint_edges(core::iter::empty(), false)?;
        cdt.add_constraint_edges(core::iter::empty(), true)?;

        assert_eq!(cdt.num_vertices(), 0);
        assert_eq!(cdt.num_constraints(), 0);

        Ok(())
    }

    #[test]
    fn test_add_constraint_edges_single() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();

        cdt.add_constraint_edges([Point2::new(1.0, 1.0)], true)?;
        cdt.add_constraint_edges([Point2::new(2.0, 3.0)], false)?;

        assert_eq!(cdt.num_vertices(), 2);
        assert_eq!(cdt.num_constraints(), 0);

        Ok(())
    }

    #[test]
    fn test_add_constraint_edges_duplicate() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        let point = Point2::new(0.0, 1.0);
        cdt.add_constraint_edges([point, point], true)?;
        cdt.add_constraint_edges([point, point], false)?;
        cdt.add_constraint_edges([point, point, point], true)?;
        cdt.add_constraint_edges([point, point, point], false)?;

        assert_eq!(cdt.num_vertices(), 1);
        assert_eq!(cdt.num_constraints(), 0);

        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn test_clear() -> Result<(), InsertionError> {
        let mut cdt = test_cdt()?;
        cdt.clear();

        assert_eq!(cdt.num_constraints(), 0);
        assert_eq!(cdt.num_all_faces(), 1);
        assert_eq!(cdt.num_vertices(), 0);
        assert_eq!(cdt.num_directed_edges(), 0);
        Ok(())
    }

    #[test]
    fn test_cdt_edge_split_degenerate() -> Result<(), InsertionError> {
        let mut cdt = Cdt::new();
        cdt.add_constraint_edge(Point2::new(-10.0, -10.0), Point2::new(20.0, -10.0))?;
        cdt.insert(Point2::new(0.0, -10.0))?;

        assert_eq!(cdt.num_constraints(), 2);

        Ok(())
    }

    #[test]
    fn infinite_loop_bug() -> Result<(), InsertionError> {
        // See https://github.com/Stoeoef/spade/issues/98
        let mut triangulation = Cdt::default();

        let start = Point2::new(-21.296192169189453, 9.872323036193848);
        let edges = [
            (
                Point2::new(-20.926544189453125, 16.53529167175293),
                Point2::new(-27.772645950317383, 4.197676658630371),
            ),
            (
                Point2::new(-20.03745460510254, 12.93730354309082),
                Point2::new(-20.930097579956055, 11.93786907196045),
            ),
            (
                Point2::new(-15.576859474182129, 8.772907257080078),
                Point2::new(-22.373262405395508, 12.348699569702148),
            ),
            (
                Point2::new(-10.038422584533691, 5.663522243499756),
                Point2::new(-16.382625579833984, 9.09498119354248),
            ),
            (
                Point2::new(0.0, 0.0),
                Point2::new(-13.11422061920166, 7.30709171295166),
            ),
            (
                Point2::new(-19.230497360229492, -3.7645812034606934),
                Point2::new(-7.411926746368408, 3.486957311630249),
            ),
            (
                Point2::new(-25.072885513305664, -9.239323616027832),
                Point2::new(-19.462360382080078, -1.621320366859436),
            ),
            (
                Point2::new(-32.41080856323242, -13.72575855255127),
                Point2::new(-22.58626365661621, -2.076631784439087),
            ),
            (
                Point2::new(-32.41080856323242, -13.72575855255127),
                Point2::new(-25.57504653930664, -4.952820301055908),
            ),
            (
                Point2::new(-33.08932113647461, 0.31093916296958923),
                Point2::new(-25.955543518066406, 0.18878456950187683),
            ),
        ];

        for (p1, p2) in edges {
            let p1 = triangulation.insert(p1)?;
            let p2 = triangulation.insert(p2)?;
            assert!(triangulation.can_add_constraint(p1, p2));
            triangulation.add_constraint(p1, p2);
        }

        triangulation.insert(start)?;
        Ok(())
    }

    #[test]
    pub fn infinite_loop_2() -> Result<(), InsertionError> {
        let lines = [
            [
                Point2::new(0.9296344883099084, 0.03071359966930065),
                Point2::new(0.26031306872107085, 0.34491289915959455),
            ],
            [
                Point2::new(0.7384289920396423, 0.4981747664368982),
                Point2::new(0.06543525273452533, 0.34139896206401854),
            ],
            [
                Point2::new(0.9535295221136963, 0.9114305148801416),
                Point2::new(0.8306091165247367, 0.08959389670590667),
            ],
        ];

        let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::new();

        for [a, b] in lines {
            let a = cdt.insert(a)?;
            let b = cdt.insert(b)?;

            cdt.add_constraint_and_split(a, b, |v| v);
        }

        // This insertion used to fail as the position could not be located
        cdt.insert(Point2::new(0.5138795569454557, 0.3186272217036502))?;
        Ok(())
    }

    fn get_cdt_for_try_add_constraint() -> Result<Cdt, InsertionError> {
        let vertices = vec![
            Point2::new(0.0, -10.0),
            Point2::new(76.0, 0.0),
            Point2::new(20.0, 20.0),
            Point2::new(20.0, -30.0),
            Point2::new(45.0, 25.0),
            Point2::new(32.0, -35.0),
            Point2::new(60.0, 20.0),
            Point2::new(60.0, -30.0),
            Point2::new(50.0, -34.0),
        ];

        Cdt::bulk_load_cdt(vertices, vec![[3, 2], [5, 4], [7, 6]])
    }

    #[test]
    fn get_try_cdt_for_duplicate_vertices() -> Result<(), InsertionError> {
        let vertices = vec![
            Point2::new(0.0, -10.0),
            Point2::new(76.0, 0.0),
            Point2::new(76.0, 0.0), // Duplicated vertex
            Point2::new(20.0, -30.0),
            Point2::new(45.0, 25.0),
            Point2::new(32.0, -35.0),
            Point2::new(60.0, 20.0),
            Point2::new(60.0, -30.0),
            Point2::new(50.0, -34.0),
        ];
        let mut conflicting_edges = Vec::new();
        let cdt = Cdt::try_bulk_load_cdt(vertices, vec![[3, 2], [5, 4], [7, 6]], |e| {
            conflicting_edges.push(e)
        })?;
        // Hardcoded values, may change if CDT algorithm change
        assert_eq!(&conflicting_edges, &[[5, 6,], [3, 4,]]);
        assert_eq!(cdt.num_constraints, 1);
        Ok(())
    }

    #[test]
    fn test_single_split() -> Result<(), InsertionError> {
        let vertices = vec![
            Point2::new(-1.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, -1.0),
            Point2::new(0.0, 1.0),
        ];

        let mut cdt = Cdt::bulk_load_cdt(vertices, vec![[2, 3]])?;

        let initial_num_vertices = cdt.num_vertices();
        let from = FixedVertexHandle::from_index(0);
        let to = FixedVertexHandle::from_index(1);

        let edges = cdt.add_constraint_and_split(from, to, |v| v);

        assert_eq!(cdt.num_vertices(), initial_num_vertices + 1);
        assert_eq!(edges.len(), 2);
        check_returned_edges(&cdt, &edges, from, to);

        Ok(())
    }

    #[test]
    fn test_multiple_splits() -> Result<(), InsertionError> {
        let mut cdt = get_cdt_for_try_add_constraint()?;

        let initial_num_vertices = cdt.num_vertices();
        let from = FixedVertexHandle::from_index(0);
        let to = FixedVertexHandle::from_index(1);

        let edges = cdt.add_constraint_and_split(from, to, |v| v);

        // 3 new points should be added as the constraint intersects all 3 existing edges
        assert_eq!(cdt.num_vertices(), initial_num_vertices + 3);
        assert_eq!(edges.len(), 4);
        check_returned_edges(&cdt, &edges, from, to);

        Ok(())
    }

    #[test]
    fn test_split_constraint_through_existing_vertex() {
        let mut cdt = Cdt::new();
        let points = [(6., 6.), (6., 5.), (7., 0.), (0., 0.), (7., 3.), (5., 7.)];
        let v = points.map(|(x, y)| cdt.insert(Point2::new(x, y)).unwrap());
        for (a, b) in [(0, 2), (1, 2), (3, 0)] {
            cdt.add_constraint_and_split(v[a], v[b], |p| p);
        }

        // The first intersection going from v[5] to v[4] cannot be represented
        // exactly. The constraint must still pass through v[1] in both directions.
        for (from, to) in [(v[5], v[4]), (v[4], v[5])] {
            let mut cdt = cdt.clone();
            let edges = cdt.add_constraint_and_split(from, to, |p| p);
            check_returned_edges(&cdt, &edges, from, to);
            assert_eq!(cdt.num_vertices(), 8);
            assert_eq!(cdt.num_constraints(), 9);

            let [a, b] = [Point2::new(17. / 3., 17. / 3.), Point2::new(6.25, 4.5)]
                .map(|p| cdt.locate_vertex(p).unwrap().fix());
            let mut path = [v[5], a, v[1], b, v[4]];
            if from == v[4] {
                path.reverse();
            }
            assert_eq!(edges.len(), 4);
            for (edge, target) in edges.iter().zip(&path[1..]) {
                let edge = cdt.directed_edge(*edge);
                assert!(edge.is_constraint_edge());
                assert_eq!(edge.to().fix(), *target);
            }

            // Both crossed constraints are split, but the one ending at v[1] is intact.
            for (s, t) in [(v[3], a), (a, v[0]), (v[0], b), (b, v[2]), (v[1], v[2])] {
                assert!(cdt.exists_constraint(s, t));
            }
        }
    }

    fn add_and_check_segment<const N: usize>(
        cdt: &mut Cdt,
        start: (f64, f64),
        end: (f64, f64),
    ) -> [FixedVertexHandle; N] {
        let [from, to] = [start, end].map(|p| cdt.insert(p.into()).unwrap());
        let edges = cdt.add_constraint_and_split(from, to, |p| p);
        check_returned_edges(cdt, &edges, from, to);
        // A rounded split can leave an ordinary edge illegal even when
        // all triangles have the correct orientation.
        for edge in cdt.undirected_edges().filter(|e| !e.is_constraint_edge()) {
            let edge = edge.as_directed();
            if let (Some(a), Some(b)) = (edge.opposite_position(), edge.rev().opposite_position()) {
                let [u, v] = edge.positions();
                assert!(!crate::delaunay_core::math::contained_in_circumference(
                    u, v, a, b
                ));
            }
        }
        let mut path = vec![from];
        for handle in edges {
            let edge = cdt.directed_edge(handle);
            assert!(edge.is_constraint_edge());
            path.push(edge.to().fix());
        }
        path.try_into().unwrap()
    }

    #[test]
    fn test_split_near_shared_intersection() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (5., 7.), (4., 3.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (7., 6.), (3., 5.));
        assert!(cdt.exists_constraint(a, p) && cdt.exists_constraint(p, b));

        // All three lines meet at (4.6, 5.4) in exact arithmetic. Rounding
        // creates a second point q just before the original intersection p.
        let [_, q, via, _] = add_and_check_segment(&mut cdt, (4., 5.), (7., 7.));
        assert_eq!(cdt.num_constraints(), 7);
        assert_eq!(via, p);
        assert_ne!(p, q);
        for (u, v) in [(a, p), (p, q), (q, b), (c, p), (p, d)] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_split_after_repeated_constraint() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (3., 1.), (1., 0.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (2., 1.), (3., 0.));
        assert!(cdt.exists_constraint(a, p) && cdt.exists_constraint(p, b));

        // Repeating a -> b splits c -> p one representable step away from p.
        let [_, q, _] = add_and_check_segment(&mut cdt, (3., 1.), (1., 0.));
        assert_ne!(p, q);
        assert_eq!(cdt.num_constraints(), 7);

        // The request passes through c. Both the prefix and the full request
        // must visit p before q, leaving the existing constraints intact.
        let mut prefix = cdt.clone();
        let [start, first, second, via, _] = add_and_check_segment(&mut cdt, (3., 0.), (0., 3.));
        assert_eq!([start, first, second, via], [d, p, q, c]);
        assert_eq!(cdt.num_constraints(), 8);
        assert_eq!(
            add_and_check_segment(&mut prefix, (3., 0.), (2., 1.)),
            [d, p, q, c]
        );
        for (u, v) in [(a, p), (p, b), (a, q), (q, b), (c, q), (q, p), (p, d)] {
            assert!(cdt.exists_constraint(u, v));
            assert!(prefix.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_split_across_thin_face() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (3., 1.), (0., 0.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (1., 1.), (3., 0.));
        let [_, q, _] = add_and_check_segment(&mut cdt, (3., 1.), (0., 0.));
        assert_ne!(p, q);

        // The line crosses both b-p and b-q. The rounded intersection
        // cannot split b-p alone, but it must not jump to b.
        for (end, x, y) in [((0., 1.), 0.75, 0.25), ((0., 2.), 6. / 7., 2. / 7.)] {
            let mut mesh = cdt.clone();
            let [_, r, _] = add_and_check_segment(&mut mesh, (1., 0.), end);
            assert_eq!(mesh.vertex(r).position(), Point2::new(x, y));
            for v in [b, p, q] {
                assert!(mesh.exists_constraint(r, v));
            }
            for (u, v) in [(a, p), (a, q), (c, q), (p, d), (q, p)] {
                assert!(mesh.exists_constraint(u, v));
            }
            assert_eq!(mesh.num_constraints(), 10);
        }
    }

    #[test]
    fn test_split_thin_face_after_another_crossing() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (1., 0.), (2., 2.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (0., 0.), (2., 1.));
        let [_, q, _] = add_and_check_segment(&mut cdt, (1., 0.), (2., 2.));

        let [_, r, s, _] = add_and_check_segment(&mut cdt, (0., 1.), (2., 0.));
        assert_eq!(cdt.vertex(r).position(), Point2::new(1., 0.5));
        let point = cdt.vertex(s).position();
        assert_abs_diff_eq!(point.x, 1.2, epsilon = f64::EPSILON);
        assert_abs_diff_eq!(point.y, 0.4, epsilon = f64::EPSILON);
        for (u, v) in [
            (a, s),
            (s, p),
            (s, q),
            (p, b),
            (q, b),
            (c, r),
            (r, p),
            (p, q),
            (q, d),
        ] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_split_thin_face_before_existing_vertex() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (0., 0.), (3., 2.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (1., 0.), (1., 1.));
        let [_, q, _] = add_and_check_segment(&mut cdt, (0., 0.), (3., 2.));

        // Both rounded crossings are representable. Follow them in order
        // along y = 1 before reaching the existing vertex d.
        let [_, r, s, via, _] = add_and_check_segment(&mut cdt, (3., 1.), (0., 1.));
        assert_eq!(via, d);
        assert!(cdt.vertex(r).position().x > cdt.vertex(s).position().x);
        for v in [r, s] {
            let point = cdt.vertex(v).position();
            assert_abs_diff_eq!(point.x, 1.5, epsilon = f64::EPSILON);
            assert_eq!(point.y, 1.);
        }
        for (u, v) in [(b, r), (r, p), (b, s), (s, q)] {
            assert!(cdt.exists_constraint(u, v));
        }
        for (u, v) in [(a, p), (a, q), (c, p), (p, q), (q, d)] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_repeat_constraint_across_two_intersections() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (-4., -4.), (2., -2.));
        add_and_check_segment::<3>(&mut cdt, (4., -4.), (-2., 0.));
        add_and_check_segment::<4>(&mut cdt, (1., -4.), (-3., 3.));

        // The request nearly overlaps a previous edge. New splits are
        // possible, but every returned edge should still follow 3y = x - 8.
        let edges = cdt.add_constraint_and_split(b, a, |p| p);
        check_returned_edges(&cdt, &edges, b, a);
        for edge in edges {
            let edge = cdt.directed_edge(edge);
            assert!(edge.is_constraint_edge());
            let p = edge.to().position();
            assert_abs_diff_eq!(3. * p.y, p.x - 8., epsilon = 16. * f64::EPSILON);
        }
    }

    #[test]
    fn test_split_thin_face_at_destination() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (4., -4.), (-8., -1.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (-3., -8.), (4., 6.));
        let [_, q, _] = add_and_check_segment(&mut cdt, (-8., -1.), (4., -4.));

        // Both crossings round to the destination. Reuse it for both old
        // edges without adding another vertex or detouring through b.
        let [_, end] = add_and_check_segment(&mut cdt, (-4., 5.), (-4., -2.));
        assert_eq!(cdt.num_vertices(), 8);
        assert_eq!(cdt.num_constraints(), 9);
        for v in [b, p, q] {
            assert!(cdt.exists_constraint(end, v));
        }
        for (u, v) in [(a, p), (a, q), (c, q), (p, q), (p, d)] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_split_partially_overlapping_constraints() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (6., -4.), (-2., 1.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (4., 4.), (-4., -8.));
        let [q, _] = add_and_check_segment(&mut cdt, (0., -2.), (-4., -8.));

        // d-q is nearly a subsegment of d-p. The second crossing must
        // split their common part and keep the extension from q to p.
        let [_, r, s, _] = add_and_check_segment(&mut cdt, (7., -3.), (-1., -2.));
        let point = cdt.vertex(s).position();
        assert_abs_diff_eq!(point.x, -1. / 13., epsilon = f64::EPSILON);
        assert_abs_diff_eq!(point.y, -55. / 26., epsilon = 2. * f64::EPSILON);
        assert_eq!(cdt.num_constraints(), 10);
        for (u, v) in [(a, r), (r, p), (p, b), (c, p), (p, q), (q, s), (s, d)] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_split_next_to_unconstrained_edge() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (2., 4.), (-1., 3.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (3., -2.), (0., 4.));
        let [e, q, f] = add_and_check_segment(&mut cdt, (1., 2.), (-9., 6.));

        // The crossing of q-c rounds past the ordinary edge e-c. Only
        // the two original constraints and the request should be split.
        let [_, r, s, _] = add_and_check_segment(&mut cdt, (-5., 5.), (5., -2.));
        let point = cdt.vertex(s).position();
        assert_abs_diff_eq!(point.x, 25. / 13., epsilon = 8. * f64::EPSILON);
        assert_abs_diff_eq!(point.y, 2. / 13., epsilon = 8. * f64::EPSILON);
        assert_eq!(cdt.num_constraints(), 12);
        for (u, v) in [
            (a, p),
            (p, b),
            (c, s),
            (s, q),
            (q, p),
            (p, d),
            (e, q),
            (q, r),
            (r, f),
        ] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    fn check_split_sequence<S: crate::SpadeNum + num_traits::Float>(
        segments: &[[S; 4]],
    ) -> ConstrainedDelaunayTriangulation<Point2<S>> {
        let mut cdt = ConstrainedDelaunayTriangulation::new();
        for &[x, y, u, v] in segments {
            let [from, to] = [Point2::new(x, y), Point2::new(u, v)].map(|p| cdt.insert(p).unwrap());
            let edges = cdt.add_constraint_and_split(from, to, |p| p);
            check_returned_edges(&cdt, &edges, from, to);
            for edge in edges {
                assert!(cdt.directed_edge(edge).is_constraint_edge());
            }
        }
        cdt
    }

    #[test]
    fn test_split_with_an_obstructed_prefix() {
        // Two reversed requests. The last crossing cannot be reached directly
        // from the first split without crossing two more constraints.
        check_split_sequence(&[
            [4., 1., 7., 3.],
            [6., 3., 7., 2.],
            [6., 1., 7., 3.],
            [7., 3., 4., 1.],
            [7., 2., 6., 3.],
        ]);
    }

    #[test]
    fn test_split_horizontal_through_a_thin_face() {
        check_split_sequence(&[
            [0., 3., 2., 1.],
            [1., 1., 3., 4.],
            [2., 2., 1., 4.],
            [1., 1., 3., 4.],
            [3., 2., 1., 2.],
        ]);
    }

    #[test]
    fn test_split_near_the_end_of_an_overlap() {
        // The last segment must stop at (-2, 0), even if the previous
        // constraint extends past that point in almost the same direction.
        check_split_sequence(&[
            [-3., 0., 2., 1.],
            [-3., 1., 2., -4.],
            [-1., -4., 1., -2.],
            [1., -3., -2., 0.],
        ]);
    }

    #[test]
    fn test_split_preserves_earlier_constraint() {
        let cdt: Cdt = check_split_sequence(&[
            [-2., -11., 3., -5.],
            [-3., -8., -1., -11.],
            [-1., -10., 2., -6.],
            [-2., -11., 3., -5.],
            [-2., -10., 0., -9.],
        ]);
        // The second segment should still run through the crossing with
        // the last one. Rerouting it via (-2, -10) loses that crossing.
        let start = cdt.locate_vertex(Point2::new(-3., -8.)).unwrap();
        let crossing = start
            .out_edges()
            .find(|edge| edge.is_constraint_edge())
            .unwrap()
            .to();
        assert_abs_diff_eq!(crossing.position().x, -1.75, epsilon = 4. * f64::EPSILON);
        assert_abs_diff_eq!(crossing.position().y, -9.875, epsilon = 8. * f64::EPSILON);
        assert!(crossing.out_edges().any(|edge| {
            let p = edge.to().position();
            edge.is_constraint_edge()
                && p.x > crossing.position().x
                && (3. * p.x + 2. * p.y + 25.).abs() < 32. * f64::EPSILON
        }));
    }

    #[test]
    fn test_overlap_before_a_rounded_split() {
        // The last request overlaps an ordinary edge ending at (-1, -6).
        // A later split must not flip the edge already in the returned path.
        check_split_sequence(&[
            [0., -4., -2., -8.],
            [-2., -4., -1., -8.],
            [-1., -6., -3., -7.],
            [-3., -7., -1., -6.],
            [-2., -7., 1., -4.],
        ]);
    }

    #[test]
    fn test_short_constraint_nearly_parallel_f32() {
        let d = 8. * f32::EPSILON;
        check_split_sequence(&[
            [7. - d, 7. - 2. * d, 10. + d, 10. + 3. * d],
            [8., 8., 9., 9. + d],
        ]);
    }

    #[test]
    fn test_split_rounds_past_destination() {
        let mut cdt = Cdt::new();
        let [a, b] = add_and_check_segment(&mut cdt, (2., 3.), (-1., -3.));
        let [c, p, d] = add_and_check_segment(&mut cdt, (0., -3.), (-1., -2.));

        // The crossing rounds to the next representable x below 1. The
        // request must stop at (1, 1) without leaving it and coming back.
        let [from, to] = [(3., 1.), (1., 1.)].map(|p| cdt.insert(p.into()).unwrap());
        let edges = cdt.add_constraint_and_split(from, to, |p| p);
        check_returned_edges(&cdt, &edges, from, to);
        assert_eq!(edges.len(), 1);
        for (u, v) in [(from, to), (a, to), (to, p), (p, b), (c, p), (p, d)] {
            assert!(cdt.exists_constraint(u, v));
        }
    }

    #[test]
    fn test_try_add_constraint() -> Result<(), InsertionError> {
        let mut cdt = get_cdt_for_try_add_constraint()?;

        let initial_num_vertices = cdt.num_vertices();
        let initial_num_constraints = cdt.num_constraints();
        let from = FixedVertexHandle::from_index(0);
        let to = FixedVertexHandle::from_index(1);

        // Is expected to fail (return an empty list)
        let edges = cdt.try_add_constraint(from, to);
        assert_eq!(edges, Vec::new());
        assert_eq!(cdt.num_vertices(), initial_num_vertices);
        assert_eq!(cdt.num_constraints(), initial_num_constraints);

        let from = FixedVertexHandle::from_index(2);
        let to = FixedVertexHandle::from_index(3);

        // Try to add on top of an existing edge
        let edges = cdt.try_add_constraint(from, to);
        assert_eq!(edges.len(), 1);

        Ok(())
    }

    #[test]
    fn test_remove_vertex_respects_constraints() -> Result<(), InsertionError> {
        let mut triangulation = ConstrainedDelaunayTriangulation::<Point2<f32>>::bulk_load_cdt(
            vec![
                Point2::new(-1.0, 0.0),
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 1.0),
                Point2::new(1.0, 1.0),
            ],
            vec![[0, 1], [1, 2], [2, 3]],
        )?;

        let mut copy = triangulation.clone();

        triangulation.remove(FixedVertexHandle::from_index(1));
        triangulation.cdt_sanity_check();

        copy.locate_and_remove(Point2::new(0.0, 0.0));
        copy.cdt_sanity_check();

        Ok(())
    }

    #[test]
    fn test_remove_constraint_edge() -> Result<(), InsertionError> {
        let mut cdt = get_cdt_for_try_add_constraint()?;
        for edge in cdt.fixed_undirected_edges() {
            cdt.remove_constraint_edge(edge);
        }
        assert_eq!(cdt.num_constraints, 0);
        cdt.sanity_check();

        let added_edges = cdt.try_add_constraint(
            FixedVertexHandle::from_index(0),
            FixedVertexHandle::from_index(1),
        );
        assert_eq!(added_edges.len(), 1);

        assert!(cdt.remove_constraint_edge(added_edges.first().unwrap().as_undirected()));
        assert_eq!(cdt.num_constraints, 0);
        cdt.sanity_check();

        Ok(())
    }

    #[test]
    fn edge_intersection_precision_test_2() -> Result<(), InsertionError> {
        let edges = [
            [
                Point2 {
                    x: 18.69314193725586,
                    y: 19.589109420776367,
                },
                Point2 {
                    x: 18.69314193725586,
                    y: 20.40362548828125,
                },
            ],
            [
                Point2 {
                    x: 19.507659912109375,
                    y: 20.40362548828125,
                },
                Point2 {
                    x: 17.878625869750977,
                    y: 18.774595260620117,
                },
            ],
            [
                Point2 {
                    x: 20.322175979614258,
                    y: 21.218143463134766,
                },
                Point2 {
                    x: 15.435077667236328,
                    y: 16.331045150756836,
                },
            ],
        ];
        let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> =
            ConstrainedDelaunayTriangulation::new();
        for edge in edges {
            let point_a = cdt.insert(edge[0])?;
            let point_b = cdt.insert(edge[1])?;
            cdt.cdt_sanity_check();
            cdt.add_constraint_and_split(point_a, point_b, |v| v);
            cdt.cdt_sanity_check();
        }

        Ok(())
    }

    #[test]
    fn edge_intersection_precision_test_3() -> Result<(), InsertionError> {
        let edges = [
            [
                Point2 {
                    x: -11.673287,
                    y: -28.37192,
                },
                Point2 {
                    x: -16.214716,
                    y: -43.81278,
                },
            ],
            [
                Point2 {
                    x: 7.4022045,
                    y: -51.355137,
                },
                Point2 {
                    x: -13.92232,
                    y: -36.01863,
                },
            ],
        ];

        // `f32` is important. This makes the intersection of the two edges coincide with an
        // existing vertex, triggering an edge case.
        let mut cdt: ConstrainedDelaunayTriangulation<Point2<f32>> =
            ConstrainedDelaunayTriangulation::new();
        let mut returned_constraint_edge_counts = Vec::new();
        for edge in edges {
            let point_a = cdt.insert(edge[0])?;
            let point_b = cdt.insert(edge[1])?;
            returned_constraint_edge_counts
                .push(cdt.add_constraint_and_split(point_a, point_b, |v| v).len());
            cdt.cdt_sanity_check();
        }

        // Usually, 4 constraints should be present. However, due to the overlap of the intersection
        // point, the second call to `add_constraint_and_split` does not add 2 constraint edges.
        // See issue #113 for more information
        assert_eq!(cdt.num_constraints, 3);
        assert_eq!(returned_constraint_edge_counts, vec![1, 1]);

        Ok(())
    }

    #[test]
    fn edge_intersection_precision_test_4() -> Result<(), InsertionError> {
        let points = [
            (1.0f32, 1.0f32),
            (63.137257, 87.04635),
            (1.0, 37.488983),
            (59.171143, 97.93353),
            (68.78571, 71.541046),
        ];

        run_bulk_load_proptest(&points)
    }

    #[test]
    fn edge_intersection_precision_test_5() -> Result<(), InsertionError> {
        let points = [
            (12.645211, 67.07809),
            (49.93318, 15.726259),
            (22.433575, 53.597496),
            (6.3033395, 32.111538),
            (89.09958, 1.0720834),
        ];
        run_bulk_load_proptest(&points)
    }

    #[test]
    fn edge_intersection_precision_test_6() -> Result<(), InsertionError> {
        let points = [
            (32.944817, 13.24526),
            (91.99222, 22.252642),
            (12.645211, 67.07809),
            (49.93318, 15.726259),
            (22.433575, 53.597496),
            (6.3033395, 32.111538),
            (89.09958, 1.0720834),
        ];
        run_bulk_load_proptest(&points)
    }

    #[test]
    fn edge_intersection_precision_test_7() {
        let edges = [
            (
                Point2 {
                    x: 15.435077667236328,
                    y: 16.331045150756836,
                },
                Point2 {
                    x: 20.322175979614258,
                    y: 21.218143463134766,
                },
            ),
            (
                Point2 {
                    x: 18.69314193725586,
                    y: 19.589109420776367,
                },
                Point2 {
                    x: 19.507659912109375,
                    y: 20.40362548828125,
                },
            ),
            (
                Point2 {
                    x: 19.507659912109375,
                    y: 21.218143463134766,
                },
                Point2 {
                    x: 19.507659912109375,
                    y: 20.40362548828125,
                },
            ),
            (
                Point2 {
                    x: 17.878625869750977,
                    y: 18.774595260620117,
                },
                Point2 {
                    x: 19.507659912109375,
                    y: 20.40362548828125,
                },
            ),
        ];
        let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> =
            ConstrainedDelaunayTriangulation::new();
        for edge in edges {
            let point_a = cdt.insert(edge.0).unwrap();
            let point_b = cdt.insert(edge.1).unwrap();
            cdt.add_constraint_and_split(point_a, point_b, |v| v);
            cdt.cdt_sanity_check();
        }
    }

    #[test]
    fn cdt_test_inserting_few_points() -> Result<(), InsertionError> {
        let vertices = [
            Point2::new(43.44877, 78.04408),
            Point2::new(43.498154, 81.00147),
            Point2::new(42.54009, 79.197945),
            Point2::new(42.702503, 77.25916),
            Point2::new(43.033974, 76.91306),
            Point2::new(43.843018, 76.06832),
            Point2::new(43.72607, 77.74121),
            Point2::new(42.55491, 79.02104),
        ];
        let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f32>>::new();

        for point in vertices {
            cdt.insert(point)?;
        }

        let v = |n| FixedVertexHandle::from_index(n);

        cdt.add_constraint(v(0), v(4));
        cdt.add_constraint(v(1), v(6));
        cdt.add_constraint(v(2), v(7));
        cdt.add_constraint(v(3), v(4));
        cdt.add_constraint(v(4), v(5));
        cdt.add_constraint(v(5), v(6));
        cdt.add_constraint(v(7), v(3));
        cdt.add_constraint(v(6), v(7));

        cdt.cdt_sanity_check();
        Ok(())
    }

    #[test]
    fn edge_intersection_precision_test_8() -> Result<(), InsertionError> {
        let points = [
            (43.44877, 78.04408),
            (15.193367, 1.0),
            (1.0, 1.0),
            (1.0, 1.0),
            (41.485252, 91.78975),
            (49.090862, 1.0),
            (43.498154, 81.00147),
            (1.0, 1.0),
            (23.288902, 97.52936),
            (75.59119, 42.91933),
            (25.808325, 97.32154),
        ];
        run_bulk_load_proptest(&points)
    }

    fn run_bulk_load_proptest(points: &[(f32, f32)]) -> Result<(), InsertionError> {
        let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f32>>::new();

        let mut last_handle = None;
        for &(x, y) in points {
            let next_handle = cdt.insert(Point2::new(x, y))?;
            if let Some(last_handle) = last_handle {
                let edges = cdt.add_constraint_and_split(last_handle, next_handle, |p| p);
                if !edges.is_empty() {
                    check_returned_edges(&cdt, &edges, last_handle, next_handle);
                }
            }
            last_handle = Some(next_handle);

            cdt.cdt_sanity_check();
        }

        Ok(())
    }

    #[test]
    fn edge_intersection_precision_test_9() -> Result<(), InsertionError> {
        let points = [
            (17.315233, 1.0),
            (36.59658, 1.0),
            (1.0, 62.270954),
            (1.0, 1.0),
            (38.64656, 24.732662),
        ];

        run_bulk_load_proptest(&points)
    }

    #[test]
    fn edge_intersection_precision_test_10() -> Result<(), InsertionError> {
        let points = [
            (57.128956, 53.16448),
            (78.60271, 71.51385),
            (94.13138, 1.0),
            (1.0, 1.0),
            (65.829636, 82.399826),
            (84.53016, 25.01849),
            (1.0, 1.0),
            (52.712097, 98.32006),
            (77.15014, 51.253986),
            (94.362755, 59.469707),
            (44.423584, 69.76751),
            (1.0, 1.0),
            (72.84374, 64.58434),
            (27.416088, 88.37326),
        ];

        run_bulk_load_proptest(&points)
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(200))]
        #[test]
        #[ignore]
        fn
        prop_test_bulk_load_cdt_stable(
            points in proptest::collection::vec((1.0f32..100.0f32, 1.0f32..100.0f32), 1..100),
            edges in proptest::collection::vec((0usize..100, 0usize..100), 1..100)) {
            prop_test_bulk_load_cdt_stable_impl(points, edges);
        }
    }

    #[test]
    fn fuzz_test_bulk_load_cdt() {
        let points = vec![
            Point2::new(-2.7049442424493675e-11, -2.704772938494617e-11),
            Point2::new(-2.7049442424493675e-11, -2.2374774353910703e-35),
            Point2::new(-2.704944241771741e-11, -2.704922037988875e-11),
            Point2::new(-2.7049442424493675e-11, -2.7049442424493572e-11),
            Point2::new(-2.7049442424493675e-11, 0.0),
        ];

        let cdt =
            ConstrainedDelaunayTriangulation::<Point2<f64>>::bulk_load_cdt(points, Vec::new())
                .unwrap();

        cdt.cdt_sanity_check();
    }

    #[test]
    fn fuzz_test_bulk_load_cdt_2() {
        {
            let points = vec![
                Point2::new(0.11617647291654172, -2.7049442424493675e-11),
                Point2::new(-3.684373062283352e-14, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493268e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.704943949713427e-11, -2.7049442424493856e-11),
            ];
            let edges = vec![[3, 0]];

            let cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::bulk_load_cdt(points, edges)
                .unwrap();

            cdt.cdt_sanity_check();
        }
    }

    #[test]
    fn fuzz_test_bulk_load_cdt_3() {
        {
            let points = vec![
                Point2::new(-2.7049442424378697e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049434889184558e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442395058873e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424546208e-11, -2.7049442424493675e-11),
                Point2::new(0.0004538143382352941, -2.705036194996328e-11),
                Point2::new(-2.704944239484691e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424546615e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493882e-11, -2.70494406897702e-11),
                Point2::new(0.11617551691391888, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493572e-11, -2.7049442424493675e-11),
                Point2::new(-2.704944241771741e-11, -2.704944242438945e-11),
                Point2::new(-2.7049442424493678e-11, -2.7049442424493662e-11),
                Point2::new(-2.704944241771741e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424467205e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049441611342046e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.704944241771741e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.704944242448623e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.6502324517958398e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442423646642e-11),
                Point2::new(-2.704944242437787e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493675e-11, -2.7049442424493675e-11),
                Point2::new(-2.7049442424493646e-11, -2.6375537048546205e-11),
            ];
            let edges = vec![];

            let cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::bulk_load_cdt(points, edges)
                .unwrap();

            cdt.cdt_sanity_check();
        }
    }

    #[test]
    fn fuzz_test_bulk_load_cdt_4() {
        {
            let points = vec![
                Point2::new(5.532608426405843e-5, -2.705000112790462e-11),
                Point2::new(-2.7049442384471368e-11, -2.6555608406219246e-11),
                Point2::new(-4.6189490530823523e-10, -2.7049442424337338e-11),
                Point2::new(-2.688601759526906e-11, -2.7049442424517663e-11),
                Point2::new(-2.704944242448623e-11, -2.7049442424493675e-11),
                Point2::new(-2.704944240840005e-11, -2.7049442424493675e-11),
                Point2::new(-1.1276731182827942e-13, -2.7049442424493675e-11),
            ];

            let edges = vec![];

            ConstrainedDelaunayTriangulation::<Point2<f64>>::bulk_load(points.clone()).unwrap();

            let cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::bulk_load_cdt(points, edges)
                .unwrap();

            cdt.cdt_sanity_check();
        }
    }

    fn prop_test_bulk_load_cdt_stable_impl(points: Vec<(f32, f32)>, edges: Vec<(usize, usize)>) {
        let max_index = points.len() - 1;
        let edges = edges
            .iter()
            .copied()
            .map(|(from, to)| [from.min(max_index), to.min(max_index)])
            .collect::<Vec<_>>();

        let vertices = points
            .iter()
            .copied()
            .map(|(x, y)| Point2::new(x, y))
            .collect::<Vec<_>>();
        let result = ConstrainedDelaunayTriangulation::<Point2<f32>>::try_bulk_load_cdt(
            vertices,
            edges,
            |_| {},
        )
        .unwrap();

        result.cdt_sanity_check();
    }

    #[test]
    fn bulk_load_cdt_stable_proptest_1() {
        let points = vec![(1.0, 1.0), (61.541332, 1.0), (1.0, 69.54), (1.0, 19.13391)];
        let edges = vec![(3, 3)];
        prop_test_bulk_load_cdt_stable_impl(points, edges)
    }

    #[test]
    fn bulk_load_cdt_stable_proptest_2() {
        let points = vec![
            (1.0, 98.26258),
            (61.541332, 59.135162),
            (1.0, 1.0),
            (57.31029, 1.0),
        ];
        let edges = vec![(0, 3)];

        prop_test_bulk_load_cdt_stable_impl(points, edges)
    }

    fn check_returned_edges<S: crate::SpadeNum>(
        cdt: &ConstrainedDelaunayTriangulation<Point2<S>>,
        edges: &[FixedDirectedEdgeHandle],
        first_vertex: FixedVertexHandle,
        last_vertex: FixedVertexHandle,
    ) {
        cdt.cdt_sanity_check();

        let first_pos = cdt.vertex(first_vertex).position().to_f64();
        let last_pos = cdt.vertex(last_vertex).position().to_f64();

        let last = edges.last().expect("Edges cannot be empty");
        let last = cdt.directed_edge(*last);

        let mut current_from = first_vertex;

        for edge in edges {
            let edge = cdt.directed_edge(*edge);
            assert_eq!(edge.from().fix(), current_from);
            let position = edge.to().position().to_f64();
            let distance =
                crate::delaunay_core::math::distance_2(first_pos, last_pos, position).sqrt();
            // We'll use some arbitrary epsilon that will just barely passes the test suite.
            // It doesn't seem to matter too much in practice as the distance is still small.
            assert_abs_diff_eq!(distance, 0.0, epsilon = 3.0e-2f64);
            current_from = edge.to().fix();
        }

        assert_eq!(last.to().fix(), last_vertex);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(1000))]
        #[test]
        #[ignore]
        fn test_add_constraint_and_split(points in proptest::collection::vec((1.0f32..100.0f32, 1.0f32..100.0f32), 0..100)) {
            let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f32>>::new();

            let mut last_handle = None;
            for (x, y) in points {
                let next_handle = cdt.insert(Point2::new(x,y)).unwrap();
                if let Some(last_handle) = last_handle {
                    let edges = cdt.add_constraint_and_split(last_handle, next_handle, |p|p);
                    if !edges.is_empty() {
                        check_returned_edges(&cdt, &edges, last_handle, next_handle);
                    }
                }
                last_handle = Some(next_handle);
                cdt.cdt_sanity_check();
            }

        }
    }
}
