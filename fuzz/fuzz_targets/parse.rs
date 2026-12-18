//! Every string parser returns `Ok` or `Err` on any input; none panics.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let text = String::from_utf8_lossy(data);
    let _ = sdfrust::parse_sdf_string(&text);
    let _ = sdfrust::parse_sdf_v3000_string(&text);
    let _ = sdfrust::parse_sdf_auto_string(&text);
    let _ = sdfrust::parse_mol2_string(&text);
    let _ = sdfrust::parse_xyz_string(&text);
    let _ = sdfrust::parse_auto_string(&text);
    let _ = sdfrust::parse_sdf_string_multi(&text);
    let _ = sdfrust::parse_sdf_v3000_string_multi(&text);
    let _ = sdfrust::parse_sdf_auto_string_multi(&text);
    let _ = sdfrust::parse_mol2_string_multi(&text);
    let _ = sdfrust::parse_xyz_string_multi(&text);
    let _ = sdfrust::parse_auto_string_multi(&text);
    let _ = sdfrust::detect_format(&text);
});
