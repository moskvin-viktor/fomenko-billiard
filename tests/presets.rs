//! Preset sanity checks.

/// Every preset's `start_center` lies inside its domain — including confocal
/// presets, where it is unused today but must not be a trap for future code.
#[test]
fn every_start_center_is_inside_its_domain() {
    for p in billiards::presets::all_presets() {
        assert!(
            p.domain.contains(p.start_center),
            "{}: start_center {:?} is outside the domain",
            p.label,
            p.start_center
        );
    }
}
