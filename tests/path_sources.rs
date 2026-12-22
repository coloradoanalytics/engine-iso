//! Path sources: a point source moved along a line, where each receiver takes
//! only its loudest position. An engine interpretation, not an ISO case. The
//! references are separate calculations of ordinary point sources at the
//! same positions.
use iso_rust::calculate;
use serde_json::{Value, json};
use std::sync::atomic::AtomicBool;

const SPECTRUM: [f64; 8] = [102., 98., 96., 95., 94., 92., 88., 80.];
const A: [f64; 8] = [-26.2, -16.1, -8.6, -3.2, 0., 1.2, 1., -1.1];

fn run(request: &Value) -> Result<Value, iso_rust::types::Diagnostic> {
    calculate(request, &AtomicBool::new(false), &|_, _| {})
}
fn energy(level: &Value) -> f64 {
    level.as_f64().map_or(0., |l| 10f64.powf(l / 10.))
}
fn weighted(result: &Value) -> f64 {
    (0..8)
        .map(|b| energy(&result["octave_db"][b]) * 10f64.powf(A[b] / 10.))
        .sum()
}
/// Positions of `path()`: every 7 m, the corner at 30 m and the end at 50 m.
fn distances() -> Vec<f64> {
    vec![0., 7., 14., 21., 28., 30., 35., 42., 49., 50.]
}
fn place(d: f64) -> [f64; 3] {
    if d <= 30. {
        [-20. + d, -12., 1.]
    } else {
        [10., -12. + (d - 30.), 1.]
    }
}
fn path() -> Value {
    json!({"id":"path","kind":"path","vertices":[[-20,-12,1],[10,-12,1],[10,8,1]],
        "spacing_m":7,"power_basis":"total_power","spectrum":SPECTRUM})
}
/// A building, a barrier, second-order reflections, points and a grid.
fn scene(sources: Value) -> Value {
    json!({
        "sources":sources,
        "receivers":[{"id":"r1","position":[-15,20,2]},{"id":"r2","position":[45,-3,4]},{"id":"r3","position":[5,-30,1.5]}],
        "area_receivers":[{"id":"grid","boundary":[[-30,-40],[50,-40],[50,40],[-30,40]],"spacing_m":17,"height_m":1.5}],
        "buildings":[{"id":"hall","footprint":[[18,-5,0],[30,-5,0],[30,20,0],[18,20,0]],"height_m":8}],
        "barriers":[{"id":"wall","ground_vertices":[{"position":[-18,0,0]},{"position":[4,0,0]}],"heights_m":[3,3],
            "role":"screen_and_reflector","opacity":{"kind":"declared_opaque","basis":"test"},"absorption":[0,0,0,0,0,0,0,0]}],
        "ground":{"factor":0.5},
        "terrain":{"construction_profile":"acalc_schema11"},
        "settings":{"max_reflect_order":2,"minimum_contribution_db":null},
        "output":{"area_source_contributions":true}
    })
}
fn points() -> Vec<Value> {
    distances()
        .iter()
        .map(|d| json!({"id":"path","kind":"point","position":place(*d),"spectrum":SPECTRUM}))
        .collect()
}
/// Per receiver, the index of the loudest reference run and its result.
fn references() -> Vec<(usize, Value)> {
    let runs: Vec<Value> = points()
        .into_iter()
        .map(|p| run(&scene(json!([p]))).unwrap())
        .collect();
    (0..runs[0]["receivers"].as_array().unwrap().len())
        .map(|ri| {
            let mut best = 0;
            for i in 1..runs.len() {
                if weighted(&runs[i]["receivers"][ri]) > weighted(&runs[best]["receivers"][ri]) {
                    best = i;
                }
            }
            (best, runs[best]["receivers"][ri].clone())
        })
        .collect()
}

#[test]
fn each_receiver_takes_every_band_from_its_loudest_position() {
    let result = run(&scene(json!([path()]))).unwrap();
    let expected = references();
    assert!(expected.len() > 15);
    let mut governing = std::collections::HashSet::new();
    for (receiver, (index, reference)) in result["receivers"]
        .as_array()
        .unwrap()
        .iter()
        .zip(&expected)
    {
        assert_eq!(receiver["octave_db"], reference["octave_db"]);
        assert_eq!(receiver["a_weighted_db"], reference["a_weighted_db"]);
        let at = &receiver["sources"][0]["path_position"];
        assert_eq!(at["index"], *index);
        let d = at["distance_m"].as_f64().unwrap();
        assert!((d - distances()[*index]).abs() < 1e-9);
        governing.insert(*index);
    }
    assert!(governing.len() > 3, "{governing:?}");
}

#[test]
fn a_band_that_is_louder_elsewhere_does_not_mix_in() {
    // A screen hides the near position, which hurts high bands most: the
    // far position governs in dBA while the near one is louder at 63 Hz.
    let near_and_far = |sources: Value| {
        json!({"sources":sources,"receivers":[{"id":"r","position":[0,20,1.5]}],"terrain":{"construction_profile":"acalc_schema11"},
            "barriers":[{"id":"wall","ground_vertices":[{"position":[-12,10,0]},{"position":[12,10,0]}],"heights_m":[2.5,2.5],
                "role":"screen_and_reflector","opacity":{"kind":"declared_opaque","basis":"test"},"absorption":[1,1,1,1,1,1,1,1]}],
            "settings":{"max_reflect_order":0,"minimum_contribution_db":null}})
    };
    let point = |p: Value| {
        run(&near_and_far(
            json!([{"id":"s","kind":"point","position":p,"spectrum":SPECTRUM}]),
        ))
        .unwrap()["receivers"][0]
            .clone()
    };
    let (near, far) = (point(json!([0, 5, 1])), point(json!([35, 5, 1])));
    assert!(energy(&near["octave_db"][0]) > energy(&far["octave_db"][0]));
    assert!(weighted(&far) > weighted(&near));
    let moved = run(&near_and_far(
        json!([{"id":"s","kind":"path","vertices":[[0,5,1],[35,5,1]],
        "spacing_m":100,"spectrum":SPECTRUM}]),
    ))
    .unwrap()["receivers"][0]
        .clone();
    assert_eq!(moved["octave_db"], far["octave_db"]);
}

#[test]
fn ties_take_the_earliest_position_and_silence_has_none() {
    let mut request = json!({"sources":[{"id":"s","kind":"path","vertices":[[-10,0,1],[10,0,1]],"spacing_m":20,"spectrum":SPECTRUM}],
        "receivers":[{"id":"r","position":[0,15,1.5]}],"settings":{"max_reflect_order":0}});
    let result = run(&request).unwrap();
    let source = &result["receivers"][0]["sources"][0];
    assert_eq!(
        source["path_position"],
        json!({"index":0,"distance_m":0.,"position":[-10.,0.,1.]})
    );
    request["sources"][0]["spectrum"] = json!([null, null, null, null, null, null, null, null]);
    let silent = run(&request).unwrap();
    let source = &silent["receivers"][0]["sources"][0];
    assert_eq!(source["state"], "exact_zero");
    assert!(source.get("path_position").is_none());
}

#[test]
fn a_path_adds_to_other_sources_and_other_paths() {
    let point = json!({"id":"fan","kind":"point","position":[-5,25,3],"spectrum":SPECTRUM});
    let mut second = path();
    second["id"] = json!("second");
    let alone = run(&scene(json!([path()]))).unwrap();
    let fan = run(&scene(json!([point]))).unwrap();
    let all = run(&scene(json!([path(), point, second]))).unwrap();
    for ri in 0..3 {
        for b in 0..8 {
            let sum = 2. * energy(&alone["receivers"][ri]["octave_db"][b])
                + energy(&fan["receivers"][ri]["octave_db"][b]);
            let level = all["receivers"][ri]["octave_db"][b].as_f64().unwrap();
            assert!((level - 10. * sum.log10()).abs() < 1e-9);
        }
        assert_eq!(all["receivers"][ri]["sources"].as_array().unwrap().len(), 3);
    }
}

#[test]
fn a_pruning_strategy_never_prunes_a_path() {
    // The path is weak beside the point source, so ranking would drop it.
    let mut weak = path();
    weak["spectrum"] = json!([40, 40, 40, 40, 40, 40, 40, 40]);
    let fan = json!({"id":"fan","kind":"point","position":[-5,25,3],"spectrum":SPECTRUM});
    let mut request = scene(json!([weak, fan]));
    let full = run(&request).unwrap();
    for strategy in ["dba", "dbc"] {
        request["settings"]["pruning_strategy"] = json!(strategy);
        let pruned = run(&request).unwrap();
        for (p, f) in pruned["receivers"]
            .as_array()
            .unwrap()
            .iter()
            .zip(full["receivers"].as_array().unwrap())
        {
            assert_eq!(p["sources"][0], f["sources"][0]);
        }
        let direct = &pruned["diagnostics"]["pruning"]["direct"];
        let pairs: u64 = direct
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum();
        assert_eq!(
            pairs as usize,
            pruned["receivers"].as_array().unwrap().len()
        );
    }
}

#[test]
fn fully_pruned_path_has_bounds_but_no_position_ledgers() {
    for mode in ["summary", "full"] {
        let mut bounds = None;
        for vertices in [
            json!([[0, 0, 1], [90, 0, 1]]),
            json!([[90, 0, 1], [0, 0, 1]]),
        ] {
            let result = run(&json!({
                "sources":[{"id":"path","kind":"path","spacing_m":10,
                    "vertices":vertices,"spectrum":SPECTRUM}],
                "receivers":[{"id":"r","position":[90,1,1.5]}],
                "settings":{"max_reflect_order":0,"minimum_contribution_db":150},
                "output":{"path_diagnostics":mode}
            }))
            .unwrap();
            let source = &result["receivers"][0]["sources"][0];
            assert_eq!(source["state"], "cutoff_limited");
            assert!(source.get("path_position").is_none());
            assert_eq!(result["path_diagnostics"], json!([]));
            assert!(source["omitted_energy"][0].as_f64().unwrap() > 0.);
            if let Some(previous) = bounds.replace(source["omitted_energy"].clone()) {
                assert_eq!(previous, source["omitted_energy"]);
            }
        }
    }
}

#[test]
fn omissions_under_a_cutoff_cover_every_position() {
    let mut omitted = 0;
    for cutoff in [35., 45., 55., 65.] {
        let mut request = scene(json!([path()]));
        // The direct family alone: prefix cuts of reflections report nothing.
        request["settings"]["max_reflect_order"] = json!(0);
        let full = run(&request).unwrap();
        request["settings"]["minimum_contribution_db"] = json!(cutoff);
        let cut = run(&request).unwrap();
        for (c, f) in cut["receivers"]
            .as_array()
            .unwrap()
            .iter()
            .zip(full["receivers"].as_array().unwrap())
        {
            for b in 0..8 {
                let missing = c["omitted_energy"][b].as_f64().unwrap();
                omitted += usize::from(missing > 0.);
                assert!(
                    energy(&f["octave_db"][b])
                        <= (energy(&c["octave_db"][b]) + missing) * (1. + 1e-12)
                );
            }
        }
    }
    assert!(omitted > 0);
}

#[test]
fn results_do_not_depend_on_threads() {
    let mut request = scene(json!([path()]));
    request["settings"]["minimum_contribution_db"] = json!(40);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| run(&request).unwrap())
            .to_string()
    };
    let one = run(1);
    assert_eq!(one, run(3));
    assert_eq!(one, run(16));
}

#[test]
fn unusable_paths_are_rejected() {
    let error = |change: &dyn Fn(&mut Value)| {
        let mut request = scene(json!([path()]));
        change(&mut request);
        run(&request).unwrap_err()
    };
    for (field, value) in [
        ("spacing_m", json!(0)),
        ("power_basis", json!("power_per_m")),
        ("directivity", json!({})),
        ("zones", json!([])),
        ("position", json!([0, 0, 0])),
    ] {
        let found = error(&|r| r["sources"][0][field] = value.clone());
        assert_eq!(found.field, Some(format!("sources[0].{field}")));
    }
    let missing = error(&|r| {
        r["sources"][0].as_object_mut().unwrap().remove("spacing_m");
    });
    assert_eq!(missing.code, "invalid_input");
    let many = error(&|r| r["sources"][0]["spacing_m"] = json!(0.001));
    assert_eq!(many.code, "unsupported");
    assert!(many.message.contains("10000 positions"), "{}", many.message);
    // Through the hall, between two positions that are both outside it.
    let through = error(&|r| {
        r["sources"][0]["vertices"] = json!([[10, 10, 1], [40, 10, 1]]);
        r["sources"][0]["spacing_m"] = json!(100);
    });
    assert_eq!(through.code, "invalid_input");
    let transfer = error(&|r| {
        r.as_object_mut().unwrap().remove("area_receivers");
        r["sources"][0]["spectrum"] = json!([100, 100, 100, 100, 100, 100, 100, 100]);
        r["settings"]["area_absolute_tolerance"] = json!(0);
        r["output"] = json!({"source_power_transfers":true});
    });
    assert_eq!(transfer.field.as_deref(), Some("sources[0].kind"));
    let spaced = error(&|r| {
        r["sources"][0] =
            json!({"id":"p","kind":"point","position":[0,0,1],"spacing_m":1,"spectrum":SPECTRUM})
    });
    assert_eq!(spaced.field.as_deref(), Some("sources[0].spacing_m"));
}

#[test]
fn only_distinct_steps_and_vertices_consume_the_position_budget() {
    let line = |id: &str, length: f64| {
        json!({"id":id,"kind":"path","spacing_m":1,"spectrum":SPECTRUM,
            "vertices":[[0,0,1],[length,0,1]]})
    };
    let a = line("a", 4999.);
    let b = line("b", 4998.5);
    let mut request = json!({"sources":[a,b],"receivers":[{"id":"r","position":[0,15,2]}],
        "settings":{"max_reflect_order":0},"output":{"prepared_geometry":true}});
    for _ in 0..2 {
        let result = run(&request).unwrap();
        for source in result["prepared_geometry"]["sources"].as_array().unwrap() {
            assert_eq!(source["positions"].as_array().unwrap().len(), 5000);
        }
        request["sources"].as_array_mut().unwrap().reverse();
    }
    request["sources"][0] = line("a", 4999.5);
    assert_eq!(run(&request).unwrap_err().code, "unsupported");

    // One exact step, one within tolerance, then a separate step and vertex.
    request["sources"] = json!([{"id":"c","kind":"path","spacing_m":1,"spectrum":SPECTRUM,
        "vertices":[[0,0,1],[1,0,1],[2.0000005,0,1],[3.000002,0,1]]}]);
    let result = run(&request).unwrap();
    let positions = result["prepared_geometry"]["sources"][0]["positions"]
        .as_array()
        .unwrap();
    assert_eq!(positions.len(), 5);
    assert_eq!(positions[3]["distance_m"], 3.);
    request["sources"][0]["spacing_m"] = json!(1e-300);
    assert_eq!(run(&request).unwrap_err().code, "unsupported");
}

#[test]
fn path_only_pruning_reports_no_reflection_cutoffs() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let mut request = scene(json!([path()]));
    for strategy in ["dba", "dbc"] {
        request["settings"]["pruning_strategy"] = json!(strategy);
        let result = pool.install(|| run(&request).unwrap());
        let stages = result["diagnostics"]["pruning"]["stages"]
            .as_array()
            .unwrap();
        assert_eq!(stages.len(), 3);
        for stage in stages {
            assert!(stage["weighted_cutoff_db"].is_null());
            assert_eq!(stage["tasks_without_cutoff"], 0);
        }
    }
}
