use criterion::{BatchSize, BenchmarkId, Criterion, Throughput};
use rand::{RngExt, SeedableRng};
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};

type Cdt = ConstrainedDelaunayTriangulation<Point2<f64>>;
type Segment = [Point2<f64>; 2];

/// Closed rings side by side on a grid: no two constraints cross, as for the outlines of
/// areas that don't overlap.
fn rings(segments: usize) -> Vec<Segment> {
    const CORNERS: usize = 16;
    let rings = segments / CORNERS;
    let columns = (rings as f64).sqrt().ceil() as usize;
    let corner = |ring: usize, corner: usize| {
        let angle = corner as f64 / CORNERS as f64 * std::f64::consts::TAU;
        let radius = if corner % 2 == 0 { 4.5 } else { 3.0 };
        Point2::new(
            (ring % columns) as f64 * 10.0 + radius * angle.cos(),
            (ring / columns) as f64 * 10.0 + radius * angle.sin(),
        )
    };
    (0..rings)
        .flat_map(|ring| {
            (0..CORNERS).map(move |i| [corner(ring, i), corner(ring, (i + 1) % CORNERS)])
        })
        .collect()
}

/// Segments of a given length at random places and in random directions. The longer they are,
/// the more of them cross.
fn random_segments(segments: usize, length: f64) -> Vec<Segment> {
    let mut random = rand::rngs::StdRng::seed_from_u64(1);
    let size = (segments as f64).sqrt();
    (0..segments)
        .map(|_| {
            let x = random.random_range(0.0..size);
            let y = random.random_range(0.0..size);
            let angle = random.random_range(0.0..std::f64::consts::TAU);
            [
                Point2::new(x, y),
                Point2::new(x + length * angle.cos(), y + length * angle.sin()),
            ]
        })
        .collect()
}

/// Horizontal lines and then vertical lines across all of them, so that each vertical line
/// is split once for every horizontal line.
fn grid(segments: usize) -> Vec<Segment> {
    let lines = segments / 2;
    let end = lines as f64;
    let horizontal = (0..lines).map(|i| {
        let y = i as f64 + 0.5;
        [Point2::new(0.0, y), Point2::new(end, y)]
    });
    let vertical = (0..lines).map(|i| {
        let x = i as f64 + 0.5;
        [Point2::new(x, 0.0), Point2::new(x, end)]
    });
    horizontal.chain(vertical).collect()
}

/// All end points are inserted first, so that the measured part is only the constraints.
fn vertices_of(segments: &[Segment]) -> (Cdt, Vec<[spade::handles::FixedVertexHandle; 2]>) {
    let mut cdt = Cdt::new();
    let edges = segments
        .iter()
        .map(|[from, to]| [cdt.insert(*from).unwrap(), cdt.insert(*to).unwrap()])
        .collect();
    (cdt, edges)
}

fn run(
    c: &mut Criterion,
    group_name: &str,
    sizes: &[usize],
    generate: impl Fn(usize) -> Vec<Segment>,
    split: bool,
) {
    let mut group = c.benchmark_group(group_name);
    group.sample_size(20);
    for &size in sizes {
        let (cdt, edges) = vertices_of(&generate(size));
        group.throughput(Throughput::Elements(edges.len() as u64));
        group.bench_with_input(BenchmarkId::from_parameter(size), &size, |b, _| {
            b.iter_batched(
                || cdt.clone(),
                |mut cdt| {
                    for &[from, to] in &edges {
                        if split {
                            cdt.add_constraint_and_split(from, to, |point| point);
                        } else {
                            cdt.add_constraint(from, to);
                        }
                    }
                    cdt
                },
                BatchSize::LargeInput,
            )
        });
    }
    group.finish();
}

pub fn constraint_benchmark(c: &mut Criterion) {
    let sizes = [1_000, 10_000];
    run(c, "add_constraint, no crossings", &sizes, rings, false);
    run(
        c,
        "add_constraint_and_split, no crossings",
        &sizes,
        rings,
        true,
    );
    run(
        c,
        "add_constraint_and_split, few crossings",
        &sizes,
        |n| random_segments(n, 0.7),
        true,
    );
    run(
        c,
        "add_constraint_and_split, many crossings",
        &sizes,
        |n| random_segments(n, 4.0),
        true,
    );
    run(c, "add_constraint_and_split, grid", &[100, 400], grid, true);
}
