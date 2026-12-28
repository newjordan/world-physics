//! Rock names from chemistry and mode: the TAS volcanic classification from
//! an oxide analysis, and the QAPF plutonic classification from a mode.
//!
//! Sources:
//! - `tas1986.md`: Le Bas, Le Maitre, Streckeisen & Zanettin 1986, J. Petrol.
//!   27(3) 745-750. The paper itself was not read. Field vertices are the
//!   labelled intersection coordinates of the BGS RR 99-06 Figure 20b
//!   ("after Le Bas et al., 1986"), assembled into closed polygons exactly as
//!   the GeoParams.jl `TASclassification.jl` transcription lists them (which
//!   agrees with BGS, pyrolite and a gnuplot copy at every interior vertex).
//! - `qapf1976.md`: Streckeisen 1976, Earth-Sci. Rev. 12, 1-33. The paper was
//!   not read. Boundary values are the labels in BGS RR 99-06 Figures 11-12
//!   ("based on Streckeisen, 1976"); their geometric reading is the extract's.

use super::oxide::{Ox, Oxides};

// ---------------------------------------------------------------------------
// TAS
// ---------------------------------------------------------------------------

/// A TAS (total alkali-silica) result: a root name, or the sodic/potassic
/// sub-root name where the source splits a field on Na2O and K2O alone.
///
/// Two fields hold two root names each, separated by a CIPW norm
/// (tas1986.md, "Sub-field rules"): trachyte / trachydacite (normative q in
/// Q+An+Ab+Or, 20 %) and tephrite / basanite (normative olivine, 10 %). The
/// source defines no norm, so those two come back as the combined field
/// ([`Tas::TrachyteTrachydacite`], [`Tas::BasaniteTephrite`]); the caller
/// with a norm picks between them.
///
/// Not implemented, because the extract does not give them: the high-Mg
/// names (picrite, komatiite, meimechite, boninite; their TAS fields are
/// shown only in a drawing), the alkali/subalkali basalt split (normative
/// nepheline), the low/medium/high-K qualifiers, the peralkaline qualifier,
/// and the BGS rule that H2O+ < 2 % and CO2 < 0.5 % analyses only are valid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Tas {
    /// Field F.
    Foidite,
    /// Field Pc.
    Picrobasalt,
    /// Field B.
    Basalt,
    /// Field U1: tephrite (normative ol < 10 %) or basanite (> 10 %); needs a norm.
    BasaniteTephrite,
    /// Field U2.
    Phonotephrite,
    /// Field U3.
    Tephriphonolite,
    /// Field Ph.
    Phonolite,
    /// Field S1, sodic: Na2O - 2 > K2O.
    Hawaiite,
    /// Field S1, potassic.
    PotassicTrachybasalt,
    /// Field S2, sodic.
    Mugearite,
    /// Field S2, potassic.
    Shoshonite,
    /// Field S3, sodic.
    Benmoreite,
    /// Field S3, potassic.
    Latite,
    /// Field T: trachyte (normative q < 20 %) or trachydacite (> 20 %); needs a norm.
    TrachyteTrachydacite,
    /// Field O1.
    BasalticAndesite,
    /// Field O2.
    Andesite,
    /// Field O3.
    Dacite,
    /// Field R.
    Rhyolite,
    /// Not on the diagram: normalised SiO2 below 35 wt%, Na2O + K2O above
    /// 16 wt% (the extent of the source polygons), or a non-finite analysis.
    Outside,
}

impl Tas {
    /// Every result, `Outside` last.
    pub const ALL: [Tas; 19] = [
        Tas::Foidite,
        Tas::Picrobasalt,
        Tas::Basalt,
        Tas::BasaniteTephrite,
        Tas::Phonotephrite,
        Tas::Tephriphonolite,
        Tas::Phonolite,
        Tas::Hawaiite,
        Tas::PotassicTrachybasalt,
        Tas::Mugearite,
        Tas::Shoshonite,
        Tas::Benmoreite,
        Tas::Latite,
        Tas::TrachyteTrachydacite,
        Tas::BasalticAndesite,
        Tas::Andesite,
        Tas::Dacite,
        Tas::Rhyolite,
        Tas::Outside,
    ];

    pub const fn name(self) -> &'static str {
        match self {
            Tas::Foidite => "foidite",
            Tas::Picrobasalt => "picrobasalt",
            Tas::Basalt => "basalt",
            Tas::BasaniteTephrite => "basanite/tephrite",
            Tas::Phonotephrite => "phonotephrite",
            Tas::Tephriphonolite => "tephriphonolite",
            Tas::Phonolite => "phonolite",
            Tas::Hawaiite => "hawaiite",
            Tas::PotassicTrachybasalt => "potassic trachybasalt",
            Tas::Mugearite => "mugearite",
            Tas::Shoshonite => "shoshonite",
            Tas::Benmoreite => "benmoreite",
            Tas::Latite => "latite",
            Tas::TrachyteTrachydacite => "trachyte/trachydacite",
            Tas::BasalticAndesite => "basaltic andesite",
            Tas::Andesite => "andesite",
            Tas::Dacite => "dacite",
            Tas::Rhyolite => "rhyolite",
            Tas::Outside => "outside",
        }
    }
}

/// The 15 TAS fields, named by the field symbols of BGS RR 99-06 Fig 20b
/// (tas1986.md: F Pc B O1 O2 O3 R U1 U2 U3 Ph S1 S2 S3 T).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Field {
    F,
    Pc,
    B,
    O1,
    O2,
    O3,
    R,
    U1,
    U2,
    U3,
    Ph,
    S1,
    S2,
    S3,
    T,
}

// Field polygons, (SiO2 wt%, Na2O+K2O wt%), counter-clockwise. Source:
// tas1986.md, "Cross-check transcription 1: GeoParams.jl", whose vertices
// match the BGS Fig 20b labelled coordinates at every interior point.

/// F: GeoParams `foidite`. Its upper-left run (41,7)-(45,9.4)-(48.4,11.5)-
/// (52.5,14) is the BGS-labelled foidite | basanite/tephrite/phonotephrite/
/// tephriphonolite line, which BGS draws dashed because "further criteria
/// must be used" (tas1986.md, BGS Fig 20 caption): TAS alone cannot tell a
/// nephelinite from a basanite near it.
/// judgment: the lower-left corner (35,0)-(41,0) is GeoParams' closing of the
/// polygon. A rock with SiO2 35-41 and alkalis < 3 (a dunite) is therefore
/// returned as foidite; the extract does not say what the IUGS figure does
/// left of SiO2 = 41 and below alkali = 3.
const P_F: &[(f64, f64)] = &[
    (35.0, 0.0),
    (41.0, 0.0),
    (41.0, 7.0),
    (45.0, 9.4),
    (48.4, 11.5),
    (52.5, 14.0),
    (48.0, 16.0),
    (35.0, 16.0),
];
/// Pc: GeoParams `picrobasalt`; BGS (41,3),(45,3), x = 41 and 45 from 0.
const P_PC: &[(f64, f64)] = &[(41.0, 0.0), (45.0, 0.0), (45.0, 3.0), (41.0, 3.0)];
/// B: GeoParams `basalt`; BGS (45,5),(52,5), x = 45 and 52 from 0.
const P_B: &[(f64, f64)] = &[(45.0, 0.0), (52.0, 0.0), (52.0, 5.0), (45.0, 5.0)];
/// O1: GeoParams `basaltic andesite`; BGS (52,5),(57,5.9).
const P_O1: &[(f64, f64)] = &[(52.0, 0.0), (57.0, 0.0), (57.0, 5.9), (52.0, 5.0)];
/// O2: GeoParams `andesite`; BGS (57,5.9),(63,7).
const P_O2: &[(f64, f64)] = &[(57.0, 0.0), (63.0, 0.0), (63.0, 7.0), (57.0, 5.9)];
/// O3: GeoParams `dacite`. The dacite | rhyolite line runs from the BGS-labelled
/// (69,8) down to the bottom edge; GeoParams ends it at (77,0).
/// judgment: (77,0) is an edge choice the sources disagree on (BGS drawing
/// ~77.5, pyrolite 77.3); the GeoParams value is used. It is also where the
/// gnuplot copy's first segment (69,8)-(74,3), slope -1, reaches alkali 0.
const P_O3: &[(f64, f64)] = &[(63.0, 0.0), (77.0, 0.0), (69.0, 8.0), (63.0, 7.0)];
/// R: GeoParams `rhyolite`, closed at SiO2 = 100 and alkali = 16 (GeoParams'
/// stated diagram extent: SiO2 0-100, Na2O+K2O 0-16). x = 69 above (69,8) is
/// BGS-labelled; its top end is an edge choice (BGS drawing ~13, gnuplot copy
/// 13, GeoParams 16).
/// judgment: run to alkali 16 as GeoParams does so the polygons tile one
/// rectangle with no gaps.
const P_R: &[(f64, f64)] = &[(77.0, 0.0), (100.0, 0.0), (100.0, 16.0), (69.0, 16.0), (69.0, 8.0)];
/// U1: GeoParams `basanite` = BGS field U1 (basanite / tephrite).
const P_U1: &[(f64, f64)] = &[(41.0, 3.0), (45.0, 3.0), (45.0, 5.0), (49.4, 7.3), (45.0, 9.4), (41.0, 7.0)];
/// U2: GeoParams `phonotephrite`.
const P_U2: &[(f64, f64)] = &[(49.4, 7.3), (53.0, 9.3), (48.4, 11.5), (45.0, 9.4)];
/// U3: GeoParams `tephriphonolite`.
const P_U3: &[(f64, f64)] = &[(53.0, 9.3), (57.6, 11.7), (52.5, 14.0), (48.4, 11.5)];
/// Ph: GeoParams `phonolite`. The Ph | T line (57.6,11.7) to (65,16) is
/// GeoParams' edge choice; BGS labels (61,13.5) on it (0.18 wt% below the
/// GeoParams line at SiO2 = 61) and ends the drawing near (62.7,14.5),
/// pyrolite at (63,16.2). The Ph | F line ends at (48,16) here; BGS reads
/// (48.3,15.7), the gnuplot copy starts at (50,15.1).
/// judgment: GeoParams' ends, for one closed tiling of the rectangle.
const P_PH: &[(f64, f64)] = &[(52.5, 14.0), (57.6, 11.7), (65.0, 16.0), (48.0, 16.0)];
/// S1: GeoParams `trachybasalt`.
const P_S1: &[(f64, f64)] = &[(45.0, 5.0), (52.0, 5.0), (49.4, 7.3)];
/// S2: GeoParams `basaltic trachyandesite`.
const P_S2: &[(f64, f64)] = &[(52.0, 5.0), (57.0, 5.9), (53.0, 9.3), (49.4, 7.3)];
/// S3: GeoParams `trachyandesite`.
const P_S3: &[(f64, f64)] = &[(57.0, 5.9), (63.0, 7.0), (57.6, 11.7), (53.0, 9.3)];
/// T: GeoParams `trachyte` = BGS field T (trachyte / trachydacite).
const P_T: &[(f64, f64)] = &[(63.0, 7.0), (69.0, 8.0), (69.0, 16.0), (65.0, 16.0), (57.6, 11.7)];

/// The fields in tie-break order.
/// judgment: the source does not say which field owns a point exactly on a
/// shared line; the first field in this table (GeoParams' file order) wins,
/// so no analysis on a line falls between fields or off the diagram.
const FIELDS: [(Field, &[(f64, f64)]); 15] = [
    (Field::F, P_F),
    (Field::Pc, P_PC),
    (Field::U1, P_U1),
    (Field::U2, P_U2),
    (Field::U3, P_U3),
    (Field::Ph, P_PH),
    (Field::B, P_B),
    (Field::S1, P_S1),
    (Field::S2, P_S2),
    (Field::S3, P_S3),
    (Field::T, P_T),
    (Field::O1, P_O1),
    (Field::O2, P_O2),
    (Field::O3, P_O3),
    (Field::R, P_R),
];

/// Sodic when Na2O minus this exceeds K2O: BGS RR 99-06 sec. 5.2.5 ("If Na2O
/// minus 2 is greater than K2O the rock is considered to be sodic"), for
/// S1 (hawaiite / potassic trachybasalt), S2 (mugearite / shoshonite) and
/// S3 (benmoreite / latite); tas1986.md, "Sub-field rules".
const SODIC_NA2O_MINUS: f64 = 2.0;

/// Distance (wt%) within which a point counts as on a polygon edge.
/// judgment: not in the source; far below any analytical precision, only
/// there so a composition scaled to 100 % that lands on a line in exact
/// arithmetic does not fall through a rounding gap between two fields.
const EDGE_TOL: f64 = 1e-9;

/// Whether (x, y) is in the polygon, edges included.
fn in_poly(poly: &[(f64, f64)], x: f64, y: f64) -> bool {
    let n = poly.len();
    let mut inside = false;
    for i in 0..n {
        let (x1, y1) = poly[i];
        let (x2, y2) = poly[(i + 1) % n];
        // On the edge: perpendicular distance <= EDGE_TOL and within the
        // segment's bounding box (squared, to avoid a square root).
        let (dx, dy) = (x2 - x1, y2 - y1);
        let cross = dx * (y - y1) - dy * (x - x1);
        let in_box = x >= x1.min(x2) - EDGE_TOL
            && x <= x1.max(x2) + EDGE_TOL
            && y >= y1.min(y2) - EDGE_TOL
            && y <= y1.max(y2) + EDGE_TOL;
        if in_box && cross * cross <= EDGE_TOL * EDGE_TOL * (dx * dx + dy * dy) {
            return true;
        }
        // Even-odd crossing of a ray towards +x.
        if (y1 > y) != (y2 > y) && x < dx * (y - y1) / dy + x1 {
            inside = !inside;
        }
    }
    inside
}

/// Classify one point of an already 100 %-normalised analysis.
fn tas_point(sio2: f64, na2o: f64, k2o: f64) -> Tas {
    if !(sio2.is_finite() && na2o.is_finite() && k2o.is_finite()) {
        return Tas::Outside;
    }
    let alkali = na2o + k2o;
    let sodic = na2o - SODIC_NA2O_MINUS > k2o;
    for (field, poly) in FIELDS {
        if !in_poly(poly, sio2, alkali) {
            continue;
        }
        return match field {
            Field::F => Tas::Foidite,
            Field::Pc => Tas::Picrobasalt,
            Field::B => Tas::Basalt,
            Field::U1 => Tas::BasaniteTephrite,
            Field::U2 => Tas::Phonotephrite,
            Field::U3 => Tas::Tephriphonolite,
            Field::Ph => Tas::Phonolite,
            // judgment: Na2O - 2 exactly equal to K2O is not "greater", so
            // it is potassic; the source states only the > and < cases. The
            // split uses the 100 %-normalised Na2O and K2O, the basis the
            // diagram itself is read on (the source does not say).
            Field::S1 => {
                if sodic {
                    Tas::Hawaiite
                } else {
                    Tas::PotassicTrachybasalt
                }
            }
            Field::S2 => {
                if sodic {
                    Tas::Mugearite
                } else {
                    Tas::Shoshonite
                }
            }
            Field::S3 => {
                if sodic {
                    Tas::Benmoreite
                } else {
                    Tas::Latite
                }
            }
            Field::T => Tas::TrachyteTrachydacite,
            Field::O1 => Tas::BasalticAndesite,
            Field::O2 => Tas::Andesite,
            Field::O3 => Tas::Dacite,
            Field::R => Tas::Rhyolite,
        };
    }
    Tas::Outside
}

/// Name a volcanic rock from its oxide analysis on the TAS diagram.
///
/// The analysis is first recalculated to 100 % without H2O, CO2, S and Cl
/// (`Oxides::anhydrous`; BGS RR 99-06 sec. 5.2.5.1 step i, "recalculated to
/// 100% on an H2O- and CO2-free basis"), then (SiO2, Na2O + K2O) is placed
/// in the field polygons. Iron is not used: TAS needs none, and the
/// Fe2O3/FeO partition only matters for the CIPW norm the source's two
/// norm-based splits require (see [`Tas`]).
///
/// A point on a line between fields goes to the field earlier in `FIELDS`
/// (a judgment, see there). An analysis with nothing in it, or whose
/// normalised SiO2 or alkalis lie outside the polygons' rectangle (SiO2
/// 35-100, alkalis 0-16), is [`Tas::Outside`].
pub fn tas(ox: &Oxides) -> Tas {
    let d = ox.anhydrous();
    tas_point(d.get(Ox::SiO2), d.get(Ox::Na2O), d.get(Ox::K2O))
}

// ---------------------------------------------------------------------------
// QAPF
// ---------------------------------------------------------------------------

/// A QAPF (Streckeisen) plutonic field, by the IUGS field numbers.
///
/// Fields 9, 10, 13 and 14 hold two or three root names separated by the
/// average plagioclase An content (below 50 % the diorite/monzodiorite
/// names, above 50 % the gabbro names) and, in field 10, by colour index
/// (anorthosite if M < 10): qapf1976.md, BGS sec. 5.1.3. [`qapf`] takes no An
/// or M, so those come back as the combined field.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Qapf {
    /// 1a.
    Quartzolite,
    /// 1b (the Fig 11 label "quartz-rich-granitic-rock").
    QuartzRichGraniticRock,
    /// 2.
    AlkaliFeldsparGranite,
    /// 3a (granite, the P-poorer part).
    Syenogranite,
    /// 3b (granite, the P-richer part).
    Monzogranite,
    /// 4.
    Granodiorite,
    /// 5.
    Tonalite,
    /// 6*.
    QuartzAlkaliFeldsparSyenite,
    /// 7*.
    QuartzSyenite,
    /// 8*.
    QuartzMonzonite,
    /// 9*: monzodiorite or monzogabbro by An.
    QuartzMonzodioriteMonzogabbro,
    /// 10*: diorite, gabbro or anorthosite by An and M.
    QuartzDioriteGabbroAnorthosite,
    /// 6.
    AlkaliFeldsparSyenite,
    /// 7.
    Syenite,
    /// 8.
    Monzonite,
    /// 9: monzodiorite or monzogabbro by An.
    MonzodioriteMonzogabbro,
    /// 10: diorite, gabbro or anorthosite by An and M.
    DioriteGabbroAnorthosite,
    /// 6'.
    FoidBearingAlkaliFeldsparSyenite,
    /// 7'.
    FoidBearingSyenite,
    /// 8'.
    FoidBearingMonzonite,
    /// 9': foid-bearing monzodiorite or monzogabbro by An.
    FoidBearingMonzodioriteMonzogabbro,
    /// 10': foid-bearing diorite, gabbro or anorthosite by An and M.
    FoidBearingDioriteGabbroAnorthosite,
    /// 11.
    FoidSyenite,
    /// 12.
    FoidMonzosyenite,
    /// 13: foid-monzodiorite or foid-monzogabbro by An.
    FoidMonzodioriteMonzogabbro,
    /// 14: foid-diorite or foid-gabbro by An.
    FoidDioriteGabbro,
    /// 15.
    Foidolite,
    /// 16: mafic minerals above 90 %; the QAPF diagram does not apply.
    Ultramafic,
    /// Q and F both present, or a negative or non-finite mode.
    Invalid,
}

impl Qapf {
    /// Every result, `Invalid` last.
    pub const ALL: [Qapf; 29] = [
        Qapf::Quartzolite,
        Qapf::QuartzRichGraniticRock,
        Qapf::AlkaliFeldsparGranite,
        Qapf::Syenogranite,
        Qapf::Monzogranite,
        Qapf::Granodiorite,
        Qapf::Tonalite,
        Qapf::QuartzAlkaliFeldsparSyenite,
        Qapf::QuartzSyenite,
        Qapf::QuartzMonzonite,
        Qapf::QuartzMonzodioriteMonzogabbro,
        Qapf::QuartzDioriteGabbroAnorthosite,
        Qapf::AlkaliFeldsparSyenite,
        Qapf::Syenite,
        Qapf::Monzonite,
        Qapf::MonzodioriteMonzogabbro,
        Qapf::DioriteGabbroAnorthosite,
        Qapf::FoidBearingAlkaliFeldsparSyenite,
        Qapf::FoidBearingSyenite,
        Qapf::FoidBearingMonzonite,
        Qapf::FoidBearingMonzodioriteMonzogabbro,
        Qapf::FoidBearingDioriteGabbroAnorthosite,
        Qapf::FoidSyenite,
        Qapf::FoidMonzosyenite,
        Qapf::FoidMonzodioriteMonzogabbro,
        Qapf::FoidDioriteGabbro,
        Qapf::Foidolite,
        Qapf::Ultramafic,
        Qapf::Invalid,
    ];

    pub const fn name(self) -> &'static str {
        match self {
            Qapf::Quartzolite => "quartzolite",
            Qapf::QuartzRichGraniticRock => "quartz-rich granitic rock",
            Qapf::AlkaliFeldsparGranite => "alkali-feldspar granite",
            Qapf::Syenogranite => "syenogranite",
            Qapf::Monzogranite => "monzogranite",
            Qapf::Granodiorite => "granodiorite",
            Qapf::Tonalite => "tonalite",
            Qapf::QuartzAlkaliFeldsparSyenite => "quartz alkali-feldspar syenite",
            Qapf::QuartzSyenite => "quartz syenite",
            Qapf::QuartzMonzonite => "quartz monzonite",
            Qapf::QuartzMonzodioriteMonzogabbro => "quartz monzodiorite/quartz monzogabbro",
            Qapf::QuartzDioriteGabbroAnorthosite => "quartz diorite/quartz gabbro/quartz anorthosite",
            Qapf::AlkaliFeldsparSyenite => "alkali-feldspar syenite",
            Qapf::Syenite => "syenite",
            Qapf::Monzonite => "monzonite",
            Qapf::MonzodioriteMonzogabbro => "monzodiorite/monzogabbro",
            Qapf::DioriteGabbroAnorthosite => "diorite/gabbro/anorthosite",
            Qapf::FoidBearingAlkaliFeldsparSyenite => "foid-bearing alkali-feldspar syenite",
            Qapf::FoidBearingSyenite => "foid-bearing syenite",
            Qapf::FoidBearingMonzonite => "foid-bearing monzonite",
            Qapf::FoidBearingMonzodioriteMonzogabbro => "foid-bearing monzodiorite/foid-bearing monzogabbro",
            Qapf::FoidBearingDioriteGabbroAnorthosite => "foid-bearing diorite/gabbro/anorthosite",
            Qapf::FoidSyenite => "foid syenite",
            Qapf::FoidMonzosyenite => "foid monzosyenite",
            Qapf::FoidMonzodioriteMonzogabbro => "foid monzodiorite/foid monzogabbro",
            Qapf::FoidDioriteGabbro => "foid diorite/foid gabbro",
            Qapf::Foidolite => "foidolite",
            Qapf::Ultramafic => "ultramafic",
            Qapf::Invalid => "invalid",
        }
    }
}

/// Q levels in the QAP triangle, as % of Q + A + P: the Fig 11 horizontal
/// level labels 5, 20, 60, 90 (qapf1976.md, "Boundary numbers", "Q levels").
const Q_LEVELS: [f64; 4] = [5.0, 20.0, 60.0, 90.0];
/// F levels in the FAP triangle, as % of A + P + F: Fig 11 labels 10, 60.
const F_LEVELS: [f64; 2] = [10.0, 60.0];
/// Radial lines from the Q corner (and, below F = 10, from the F corner),
/// as % plagioclase of A + P: Fig 11 labels 10, 35, 65, 90, increasing from
/// the A corner to the P corner (the extract's reading, qapf1976.md).
const RADIAL_QAP: [f64; 4] = [10.0, 35.0, 65.0, 90.0];
/// Radial lines from the F corner between F = 10 and F = 60: Fig 11 labels
/// 10, 50 (vertical), 90 (qapf1976.md).
const RADIAL_FAP: [f64; 3] = [10.0, 50.0, 90.0];
/// Above this mafic content (M, %) the diagram "must not be used"; the rock
/// is field 16: BGS RR 99-06 Fig 11 caption, qapf1976.md.
const M_MAX: f64 = 90.0;

/// Fields 2, 3a, 3b, 4, 5 (Q 20-60), by `RADIAL_QAP` sector. Field 2 as
/// alkali-feldspar granite and 3a/3b as syeno-/monzogranite are Fig 11
/// labels; granodiorite (4) and tonalite (5) are BGS 5.1.3; the order of
/// sectors follows the extract's reading of the figure.
const Q_20_60: [Qapf; 5] = [
    Qapf::AlkaliFeldsparGranite,
    Qapf::Syenogranite,
    Qapf::Monzogranite,
    Qapf::Granodiorite,
    Qapf::Tonalite,
];
/// Fields 6*-10* (Q 5-20): "slightly oversaturated variants of fields 6 to
/// 10" (Fig 12 footnote), in the same sector order as 6-10.
const Q_5_20: [Qapf; 5] = [
    Qapf::QuartzAlkaliFeldsparSyenite,
    Qapf::QuartzSyenite,
    Qapf::QuartzMonzonite,
    Qapf::QuartzMonzodioriteMonzogabbro,
    Qapf::QuartzDioriteGabbroAnorthosite,
];
/// Fields 6-10 (Q 0-5 and F 0-10 side, between the two): BGS 5.1.3 (6
/// alkali-feldspar-syenite, 7 syenite, 8 monzonite, 9 monzodiorite/
/// monzogabbro, 10 diorite/gabbro/anorthosite).
const A_P_STRIP: [Qapf; 5] = [
    Qapf::AlkaliFeldsparSyenite,
    Qapf::Syenite,
    Qapf::Monzonite,
    Qapf::MonzodioriteMonzogabbro,
    Qapf::DioriteGabbroAnorthosite,
];
/// Fields 6'-10' (F 0-10): "slightly undersaturated variants" (Fig 12 footnote).
const F_0_10: [Qapf; 5] = [
    Qapf::FoidBearingAlkaliFeldsparSyenite,
    Qapf::FoidBearingSyenite,
    Qapf::FoidBearingMonzonite,
    Qapf::FoidBearingMonzodioriteMonzogabbro,
    Qapf::FoidBearingDioriteGabbroAnorthosite,
];
/// Fields 11-14 (F 10-60), by `RADIAL_FAP` sector: BGS 5.1.3 field order.
const F_10_60: [Qapf; 4] = [
    Qapf::FoidSyenite,
    Qapf::FoidMonzosyenite,
    Qapf::FoidMonzodioriteMonzogabbro,
    Qapf::FoidDioriteGabbro,
];

/// How many of `levels` the value has reached.
/// judgment: a value exactly on a level or radial line belongs to the side
/// with the larger Q, F or plagioclase fraction (the source gives no rule).
fn reached(levels: &[f64], v: f64) -> usize {
    levels.iter().filter(|&&c| v >= c).count()
}

/// Name a plutonic rock from its modal volume percents.
///
/// `q`, `a`, `p`, `f`: quartz, alkali feldspar, plagioclase and
/// feldspathoids, as volume % of the whole rock; the rest is
/// mafic M = 100 - (q + a + p + f). Q and F are mutually exclusive ("Minerals
/// in Q and F are mutually exclusive", BGS sec. 3.1): both above zero is
/// [`Qapf::Invalid`], as is any negative or non-finite mode. M above 90 is
/// field 16, [`Qapf::Ultramafic`]. Otherwise Q + A + P (or A + P + F) are
/// recalculated to 100 % (BGS sec. 3.1) and placed by the Q or F level and the
/// plagioclase fraction P / (A + P).
///
/// judgment: modes summing to more than 100 are not rejected; M is taken as
/// zero, since only the ratios of the four modes enter below M = 90. A caller
/// that already recalculated to Q + A + P = 100 gets M = 0.
///
/// Fields 9, 10, 13 and 14 are returned combined (see [`Qapf`]): the An and M
/// that split them are not arguments.
pub fn qapf(q: f64, a: f64, p: f64, f: f64) -> Qapf {
    let modes = [q, a, p, f];
    if modes.iter().any(|m| !m.is_finite() || *m < 0.0) || (q > 0.0 && f > 0.0) {
        return Qapf::Invalid;
    }
    let m = (100.0 - (q + a + p + f)).max(0.0);
    if m > M_MAX {
        return Qapf::Ultramafic;
    }
    // With M <= 90, q + a + p + f >= 10, so each denominator below that is
    // used is positive: Q < 60 % or F < 60 % leave a + p > 0, and with Q = F = 0
    // a + p is the whole sum.
    let ap = a + p;
    if f > 0.0 {
        let fp = 100.0 * f / (ap + f);
        let zone = reached(&F_LEVELS, fp);
        if zone == 2 {
            return Qapf::Foidolite;
        }
        let pf = 100.0 * p / ap;
        return if zone == 1 {
            F_10_60[reached(&RADIAL_FAP, pf)]
        } else {
            F_0_10[reached(&RADIAL_QAP, pf)]
        };
    }
    let qp = 100.0 * q / (q + ap);
    let zone = reached(&Q_LEVELS, qp);
    if zone >= 3 {
        return if zone == 4 { Qapf::Quartzolite } else { Qapf::QuartzRichGraniticRock };
    }
    let pf = 100.0 * p / ap;
    let sector = reached(&RADIAL_QAP, pf);
    match zone {
        0 => A_P_STRIP[sector],
        1 => Q_5_20[sector],
        _ => Q_20_60[sector],
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/name__tests.rs"]
mod tests;
