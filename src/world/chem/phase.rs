//! Elements, phases and their formulas, molar masses and volumes.
//!
//! A phase is a fixed-formula mineral (or ideal solid) whose formula is a row
//! of whole element counts, so a layer's element totals are exact integer
//! sums of its phase moles (design D1, section 6a of
//! the original design notes). The element
//! type is matter.rs's `El`.
//!
//! Sources:
//! - `molar-volumes.md`: the Holland & Powell ds62 records (Holland & Powell
//!   2011, J. Metamorphic Geol. 29:333-383, `tc-ds62.txt`), whose formulas
//!   (Table 1, decoded from the records; every OH oxygen counted in O and H
//!   last) and molar volumes V298 (Table 1) are used first, and Robie &
//!   Hemingway 1995 (USGS Bull. 2131), whose V298 (Table 2) fills the phases
//!   ds62 lacks and whose printed formula weights (Table 2) check the masses.
//! - `palandri-kharaka2004.md`: Palandri & Kharaka 2004 (USGS OFR 2004-1068),
//!   whose Table 29 footnote e gives the smectite formula they measured.
//! - `atomic-weights.md`: CIAAW abridged standard atomic weights 2024, as
//!   `oxide::aw`.
//! - `raw-J/phreeqc3_master_llnl.dat` (LLNL thermo.com V8 R6 as USGS phreeqc3
//!   ships it): the formulas of Montmor-Ca (name line 13860, reaction 13861)
//!   and Analcime (10056, 10057), written there with fractional counts and
//!   scaled here to whole ones.
//! - `raw-M/pitzer.dat` (USGS phreeqc3 `database/pitzer.dat`): the formulas of
//!   the eight evaporite salts, from the reaction line of each PHASES entry
//!   (the line is on each phase below). Its `Vm` lines (it has them for seven
//!   of the eight: glauberite 100.4, polyhalite 218, epsomite 147, hexahydrite
//!   132, kieserite 53.8, carnallite 173.7, bischofite 127.1) are not used:
//!   molar volumes here come from ds62 and R&H only (and greenalite's, the
//!   last phase, from the Handbook of Mineralogy's cell: below).
//! - `anoxic2-fe-silicates.md` (ANOXIC v2): greenalite, llnl.dat's formula
//!   (`Greenalite`, line 12611) and the Handbook of Mineralogy's cell.
//! - `raw-F/robie-hemingway.txt` (R&H 1995 Table 2 as the text layer reads):
//!   epsomite's formula weight (246.476) and volume (146.80), line 1685, which
//!   `molar-volumes.md` does not copy.
//!
//! - Phases 45 onward (`Pyrope` ... `Leucite`) are the ds62 end-members the
//!   metamorphic Gibbs minimisation in `thermo.rs` chooses from: each row's
//!   formula, ferric count and molar volume V298 are read from the ds62 record
//!   named on its line (`source notes: raw-F/hp/x/ds62.lf.txt`, line
//!   numbers are the record's first line; the volume is the file's kJ/kbar x
//!   10). Their G(P,T) records are in `thermo.rs`, their dissolution reactions
//!   at the end of `reaction.rs`'s table.
//!
//! A formula unit is the one the source wrote. ds62 writes enstatite and
//! ferrosilite per two silicon (Mg2Si2O6), so here they are too, and their
//! volumes are ds62's (62.62, 65.92), not R&H's per-MgSiO3 figures. Where a
//! formula is in no read source, its line carries
//! `// judgment: ideal formula, not from a read source`. Formula rows list
//! the elements in `El` order.

use super::oxide::aw;
use crate::world::matter::El;

/// One solid phase of fixed formula.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Phase {
    Forsterite,
    Fayalite,
    Enstatite,
    Ferrosilite,
    Diopside,
    Hedenbergite,
    Albite,
    Anorthite,
    /// Microcline, ds62 `mic`.
    KFeldspar,
    Quartz,
    /// Amorphous silica.
    Opal,
    Muscovite,
    Phlogopite,
    Annite,
    Tremolite,
    Magnetite,
    Ilmenite,
    Hematite,
    Goethite,
    Gibbsite,
    Kaolinite,
    Smectite,
    Illite,
    Calcite,
    Aragonite,
    Dolomite,
    Gypsum,
    Anhydrite,
    Halite,
    Sylvite,
    Pyrite,
    /// Hydroxylapatite (the book has no fluorine, so not fluorapatite).
    Apatite,
    /// Organic matter, CH2O.
    Organic,
    /// LLNL Montmor-Ca, an iron-free calcium smectite (the phase `Smectite`
    /// stands for, without P&K's iron and potassium).
    MontmorCa,
    /// LLNL Analcime, the sodium zeolite.
    Analcime,
    /// Na2Ca(SO4)2.
    Glauberite,
    /// K2MgCa2(SO4)4.2H2O.
    Polyhalite,
    /// MgSO4.7H2O.
    Epsomite,
    /// MgSO4.6H2O.
    Hexahydrite,
    /// MgSO4.H2O.
    Kieserite,
    /// KMgCl3.6H2O.
    Carnallite,
    /// MgCl2.6H2O.
    Bischofite,
    /// KMgClSO4.3H2O.
    Kainite,
    /// FeS, the LLNL `Pyrrhotite` entry (the iron sulphide of the vent
    /// chimney in `ore.rs`; a monosulphide, S at -2).
    Pyrrhotite,
    /// ds62 `py`: Mg3Al2Si3O12.
    Pyrope,
    /// ds62 `alm`: Fe3Al2Si3O12.
    Almandine,
    /// ds62 `gr`: Ca3Al2Si3O12.
    Grossular,
    /// ds62 `andr`: Ca3Fe3+2Si3O12.
    Andradite,
    /// ds62 `and`: Al2SiO5.
    Andalusite,
    /// ds62 `ky`: Al2SiO5.
    Kyanite,
    /// ds62 `sill`: Al2SiO5.
    Sillimanite,
    /// ds62 `zo`: Ca2Al3Si3O12(OH).
    Zoisite,
    /// ds62 `cz`: Ca2Al3Si3O12(OH).
    Clinozoisite,
    /// ds62 `ep`: Ca2Al2Fe3+Si3O12(OH).
    Epidote,
    /// ds62 `fep`: Ca2AlFe3+2Si3O12(OH), the iron end-member of epidote.
    FerricEpidote,
    /// ds62 `law`: CaAl2Si2O7(OH)2.H2O.
    Lawsonite,
    /// ds62 `pre`: Ca2Al2Si3O10(OH)2.
    Prehnite,
    /// ds62 `fpre`: Ca2AlFe3+Si3O10(OH)2.
    FerricPrehnite,
    /// ds62 `mpm`: Ca4MgAl5Si6O21(OH)7, the MgAl end-member.
    Pumpellyite,
    /// ds62 `fpm`: Ca4FeAl5Si6O21(OH)7, the FeAl end-member.
    FePumpellyite,
    /// ds62 `jd`: NaAlSi2O6.
    Jadeite,
    /// ds62 `acm`: NaFe3+Si2O6.
    Acmite,
    /// ds62 `wo`: CaSiO3.
    Wollastonite,
    /// ds62 `cats`: CaAl2SiO6.
    CaTschermak,
    /// ds62 `gl`: Na2Mg3Al2Si8O22(OH)2.
    Glaucophane,
    /// ds62 `fgl`: Na2Fe2+3Al2Si8O22(OH)2.
    FerroGlaucophane,
    /// ds62 `parg`: NaCa2Mg4Al3Si6O22(OH)2.
    Pargasite,
    /// ds62 `ts`: Ca2Mg3Al4Si6O22(OH)2.
    Tschermakite,
    /// ds62 `fact`: Ca2Fe2+5Si8O22(OH)2.
    FerroActinolite,
    /// ds62 `rieb`: Na2Fe2+3Fe3+2Si8O22(OH)2.
    Riebeckite,
    /// ds62 `anth`: Mg7Si8O22(OH)2.
    Anthophyllite,
    /// ds62 `grun`: Fe2+7Si8O22(OH)2.
    Grunerite,
    /// ds62 `pa`: NaAl3Si3O10(OH)2.
    Paragonite,
    /// ds62 `ma`: CaAl4Si2O10(OH)2.
    Margarite,
    /// ds62 `east`: KMg2Al3Si2O10(OH)2.
    Eastonite,
    /// ds62 `cel`: KMgAlSi4O10(OH)2.
    Celadonite,
    /// ds62 `fcel`: KFeAlSi4O10(OH)2.
    FerroCeladonite,
    /// ds62 `clin`: Mg5Al2Si3O10(OH)8.
    Clinochlore,
    /// ds62 `daph`: Fe5Al2Si3O10(OH)8.
    Daphnite,
    /// ds62 `ames`: Mg4Al4Si2O10(OH)8.
    Amesite,
    /// ds62 `sud`: Mg2Al4Si3O10(OH)8.
    Sudoite,
    /// ds62 `ta`: Mg3Si4O10(OH)2.
    Talc,
    /// ds62 `fta`: Fe3Si4O10(OH)2.
    FeTalc,
    /// ds62 `prl`: Al2Si4O10(OH)2.
    Pyrophyllite,
    /// ds62 `chr`: Mg3Si2O5(OH)4.
    Chrysotile,
    /// ds62 `liz`: Mg3Si2O5(OH)4.
    Lizardite,
    /// ds62 `atg`: Mg48Si34O85(OH)62.
    Antigorite,
    /// ds62 `br`: Mg(OH)2.
    Brucite,
    /// ds62 `abh`: NaAlSi3O8, the disordered polymorph.
    AlbiteHigh,
    /// ds62 `coe`: SiO2.
    Coesite,
    /// ds62 `lmt`: CaAl2Si4O12.4H2O.
    Laumontite,
    /// ds62 `heu`: CaAl2Si7O18.6H2O.
    Heulandite,
    /// ds62 `stlb`: CaAl2Si7O18.7H2O.
    Stilbite,
    /// ds62 `wrk`: CaAl2Si4O12.2H2O.
    Wairakite,
    /// ds62 `anl`: NaAlSi2O6.H2O.
    Analcite,
    /// ds62 `ru`: TiO2.
    Rutile,
    /// ds62 `sph`: CaTiSiO5, sphene.
    Titanite,
    /// ds62 `cor`: Al2O3.
    Corundum,
    /// ds62 `per`: MgO.
    Periclase,
    /// ds62 `sp`: MgAl2O4.
    Spinel,
    /// ds62 `herc`: FeAl2O4.
    Hercynite,
    /// ds62 `dsp`: AlO(OH).
    Diaspore,
    /// ds62 `mag`: MgCO3.
    Magnesite,
    /// ds62 `sid`: FeCO3.
    Siderite,
    /// ds62 `ank`: CaFe(CO3)2.
    Ankerite,
    /// ds62 `ne`: NaAlSiO4, nepheline (the silica-poor Na home: with it a
    /// nepheline-normative lava has an assemblage without jadeite).
    Nepheline,
    /// ds62 `lc`: KAlSi2O6, leucite (the silica-poor K home).
    Leucite,
    /// Fe3Si2O5(OH)4, greenalite: the Fe(II) serpentine, the ferrous sheet silicate an anoxic water precipitates (llnl.dat `Greenalite`,
    /// lines 12610-12616; not in ds62). The sink of the soils and the sea under an air without O2 (`weather.rs` / `realm.rs` THE AIR WITHOUT
    /// OXYGEN). Appended last so every older phase keeps its number.
    Greenalite,
    /// ds62 `rhc`: MnCO3, rhodochrosite, the Mn(II) carbonate an anoxic sea lays at its own saturation (llnl.dat `Rhodochrosite`, lines
    /// 15161-15167; `realm.rs` THE IRON SEA v4). Appended last so every older phase keeps its number.
    Rhodochrosite,
}

pub const N_PHASES: usize = 109;

pub const PHASES: [Phase; N_PHASES] = [
    Phase::Forsterite,
    Phase::Fayalite,
    Phase::Enstatite,
    Phase::Ferrosilite,
    Phase::Diopside,
    Phase::Hedenbergite,
    Phase::Albite,
    Phase::Anorthite,
    Phase::KFeldspar,
    Phase::Quartz,
    Phase::Opal,
    Phase::Muscovite,
    Phase::Phlogopite,
    Phase::Annite,
    Phase::Tremolite,
    Phase::Magnetite,
    Phase::Ilmenite,
    Phase::Hematite,
    Phase::Goethite,
    Phase::Gibbsite,
    Phase::Kaolinite,
    Phase::Smectite,
    Phase::Illite,
    Phase::Calcite,
    Phase::Aragonite,
    Phase::Dolomite,
    Phase::Gypsum,
    Phase::Anhydrite,
    Phase::Halite,
    Phase::Sylvite,
    Phase::Pyrite,
    Phase::Apatite,
    Phase::Organic,
    Phase::MontmorCa,
    Phase::Analcime,
    Phase::Glauberite,
    Phase::Polyhalite,
    Phase::Epsomite,
    Phase::Hexahydrite,
    Phase::Kieserite,
    Phase::Carnallite,
    Phase::Bischofite,
    Phase::Kainite,
    Phase::Pyrrhotite,
    Phase::Pyrope,
    Phase::Almandine,
    Phase::Grossular,
    Phase::Andradite,
    Phase::Andalusite,
    Phase::Kyanite,
    Phase::Sillimanite,
    Phase::Zoisite,
    Phase::Clinozoisite,
    Phase::Epidote,
    Phase::FerricEpidote,
    Phase::Lawsonite,
    Phase::Prehnite,
    Phase::FerricPrehnite,
    Phase::Pumpellyite,
    Phase::FePumpellyite,
    Phase::Jadeite,
    Phase::Acmite,
    Phase::Wollastonite,
    Phase::CaTschermak,
    Phase::Glaucophane,
    Phase::FerroGlaucophane,
    Phase::Pargasite,
    Phase::Tschermakite,
    Phase::FerroActinolite,
    Phase::Riebeckite,
    Phase::Anthophyllite,
    Phase::Grunerite,
    Phase::Paragonite,
    Phase::Margarite,
    Phase::Eastonite,
    Phase::Celadonite,
    Phase::FerroCeladonite,
    Phase::Clinochlore,
    Phase::Daphnite,
    Phase::Amesite,
    Phase::Sudoite,
    Phase::Talc,
    Phase::FeTalc,
    Phase::Pyrophyllite,
    Phase::Chrysotile,
    Phase::Lizardite,
    Phase::Antigorite,
    Phase::Brucite,
    Phase::AlbiteHigh,
    Phase::Coesite,
    Phase::Laumontite,
    Phase::Heulandite,
    Phase::Stilbite,
    Phase::Wairakite,
    Phase::Analcite,
    Phase::Rutile,
    Phase::Titanite,
    Phase::Corundum,
    Phase::Periclase,
    Phase::Spinel,
    Phase::Hercynite,
    Phase::Diaspore,
    Phase::Magnesite,
    Phase::Siderite,
    Phase::Ankerite,
    Phase::Nepheline,
    Phase::Leucite,
    Phase::Greenalite,
    Phase::Rhodochrosite,
];

/// The phase's name as the world prints it.
pub const fn name(p: Phase) -> &'static str {
    match p {
        Phase::Forsterite => "forsterite",
        Phase::Fayalite => "fayalite",
        Phase::Enstatite => "enstatite",
        Phase::Ferrosilite => "ferrosilite",
        Phase::Diopside => "diopside",
        Phase::Hedenbergite => "hedenbergite",
        Phase::Albite => "albite",
        Phase::Anorthite => "anorthite",
        Phase::KFeldspar => "k-feldspar",
        Phase::Quartz => "quartz",
        Phase::Opal => "opal",
        Phase::Muscovite => "muscovite",
        Phase::Phlogopite => "phlogopite",
        Phase::Annite => "annite",
        Phase::Tremolite => "tremolite",
        Phase::Magnetite => "magnetite",
        Phase::Ilmenite => "ilmenite",
        Phase::Hematite => "hematite",
        Phase::Goethite => "goethite",
        Phase::Gibbsite => "gibbsite",
        Phase::Kaolinite => "kaolinite",
        Phase::Smectite => "smectite",
        Phase::Illite => "illite",
        Phase::Calcite => "calcite",
        Phase::Aragonite => "aragonite",
        Phase::Dolomite => "dolomite",
        Phase::Gypsum => "gypsum",
        Phase::Anhydrite => "anhydrite",
        Phase::Halite => "halite",
        Phase::Sylvite => "sylvite",
        Phase::Pyrite => "pyrite",
        Phase::Apatite => "apatite",
        Phase::Organic => "organic",
        Phase::MontmorCa => "montmor-ca",
        Phase::Analcime => "analcime",
        Phase::Glauberite => "glauberite",
        Phase::Polyhalite => "polyhalite",
        Phase::Epsomite => "epsomite",
        Phase::Hexahydrite => "hexahydrite",
        Phase::Kieserite => "kieserite",
        Phase::Carnallite => "carnallite",
        Phase::Bischofite => "bischofite",
        Phase::Kainite => "kainite",
        Phase::Pyrrhotite => "pyrrhotite",
        Phase::Pyrope => "pyrope",
        Phase::Almandine => "almandine",
        Phase::Grossular => "grossular",
        Phase::Andradite => "andradite",
        Phase::Andalusite => "andalusite",
        Phase::Kyanite => "kyanite",
        Phase::Sillimanite => "sillimanite",
        Phase::Zoisite => "zoisite",
        Phase::Clinozoisite => "clinozoisite",
        Phase::Epidote => "epidote",
        Phase::FerricEpidote => "fe-epidote",
        Phase::Lawsonite => "lawsonite",
        Phase::Prehnite => "prehnite",
        Phase::FerricPrehnite => "fe-prehnite",
        Phase::Pumpellyite => "pumpellyite",
        Phase::FePumpellyite => "fe-pumpellyite",
        Phase::Jadeite => "jadeite",
        Phase::Acmite => "acmite",
        Phase::Wollastonite => "wollastonite",
        Phase::CaTschermak => "ca-tschermak",
        Phase::Glaucophane => "glaucophane",
        Phase::FerroGlaucophane => "ferro-glaucophane",
        Phase::Pargasite => "pargasite",
        Phase::Tschermakite => "tschermakite",
        Phase::FerroActinolite => "ferro-actinolite",
        Phase::Riebeckite => "riebeckite",
        Phase::Anthophyllite => "anthophyllite",
        Phase::Grunerite => "grunerite",
        Phase::Paragonite => "paragonite",
        Phase::Margarite => "margarite",
        Phase::Eastonite => "eastonite",
        Phase::Celadonite => "celadonite",
        Phase::FerroCeladonite => "ferro-celadonite",
        Phase::Clinochlore => "clinochlore",
        Phase::Daphnite => "daphnite",
        Phase::Amesite => "amesite",
        Phase::Sudoite => "sudoite",
        Phase::Talc => "talc",
        Phase::FeTalc => "fe-talc",
        Phase::Pyrophyllite => "pyrophyllite",
        Phase::Chrysotile => "chrysotile",
        Phase::Lizardite => "lizardite",
        Phase::Antigorite => "antigorite",
        Phase::Brucite => "brucite",
        Phase::AlbiteHigh => "albite-high",
        Phase::Coesite => "coesite",
        Phase::Laumontite => "laumontite",
        Phase::Heulandite => "heulandite",
        Phase::Stilbite => "stilbite",
        Phase::Wairakite => "wairakite",
        Phase::Analcite => "analcite",
        Phase::Rutile => "rutile",
        Phase::Titanite => "titanite",
        Phase::Corundum => "corundum",
        Phase::Periclase => "periclase",
        Phase::Spinel => "spinel",
        Phase::Hercynite => "hercynite",
        Phase::Diaspore => "diaspore",
        Phase::Magnesite => "magnesite",
        Phase::Siderite => "siderite",
        Phase::Ankerite => "ankerite",
        Phase::Nepheline => "nepheline",
        Phase::Leucite => "leucite",
        Phase::Greenalite => "greenalite",
        Phase::Rhodochrosite => "rhodochrosite",
    }
}

/// Whole element counts in one formula unit, in `El` order. Source of each
/// row: `molar-volumes.md` Table 1 (ds62 formula decoded from the record at
/// the file line named) unless the line says otherwise.
pub fn formula(p: Phase) -> &'static [(El, u32)] {
    match p {
        // ds62 `fo`, line 4: Mg2SiO4.
        Phase::Forsterite => &[(El::O, 4), (El::Mg, 2), (El::Si, 1)],
        // ds62 `fa`, line 8: Fe2SiO4.
        Phase::Fayalite => &[(El::O, 4), (El::Si, 1), (El::Fe, 2)],
        // ds62 `en`, line 256: Mg2Si2O6 (two MgSiO3; kept as ds62 writes it).
        Phase::Enstatite => &[(El::O, 6), (El::Mg, 2), (El::Si, 2)],
        // ds62 `fs`, line 272: Fe2Si2O6 (two FeSiO3; kept as ds62 writes it).
        Phase::Ferrosilite => &[(El::O, 6), (El::Si, 2), (El::Fe, 2)],
        // ds62 `di`, line 280: CaMgSi2O6.
        Phase::Diopside => &[(El::O, 6), (El::Mg, 1), (El::Si, 2), (El::Ca, 1)],
        // ds62 `hed`, line 284: CaFeSi2O6.
        Phase::Hedenbergite => &[(El::O, 6), (El::Si, 2), (El::Ca, 1), (El::Fe, 1)],
        // ds62 `ab` (low albite), line 532: NaAlSi3O8.
        Phase::Albite => &[(El::O, 8), (El::Na, 1), (El::Al, 1), (El::Si, 3)],
        // ds62 `an`, line 548: CaAl2Si2O8.
        Phase::Anorthite => &[(El::O, 8), (El::Al, 2), (El::Si, 2), (El::Ca, 1)],
        // ds62 `mic` (microcline), line 540: KAlSi3O8.
        Phase::KFeldspar => &[(El::O, 8), (El::Al, 1), (El::Si, 3), (El::K, 1)],
        // ds62 `q`, line 564: SiO2.
        Phase::Quartz => &[(El::O, 2), (El::Si, 1)],
        // judgment: ideal formula, not from a read source. Amorphous silica
        // as dry SiO2 (Palandri & Kharaka Table 6 rates it as "Amorphous
        // Silica" and gives no formula); opal's own water is left out.
        Phase::Opal => &[(El::O, 2), (El::Si, 1)],
        // ds62 `mu`, line 400: KAl3Si3O12H2 = KAl3Si3O10(OH)2.
        Phase::Muscovite => &[(El::H, 2), (El::O, 12), (El::Al, 3), (El::Si, 3), (El::K, 1)],
        // ds62 `phl`, line 420: KMg3AlSi3O12H2.
        Phase::Phlogopite => &[(El::H, 2), (El::O, 12), (El::Mg, 3), (El::Al, 1), (El::Si, 3), (El::K, 1)],
        // ds62 `ann`, line 424: KFe3AlSi3O12H2.
        Phase::Annite => &[(El::H, 2), (El::O, 12), (El::Al, 1), (El::Si, 3), (El::K, 1), (El::Fe, 3)],
        // ds62 `tr`, line 328: Ca2Mg5Si8O24H2 = Ca2Mg5Si8O22(OH)2.
        Phase::Tremolite => &[(El::H, 2), (El::O, 24), (El::Mg, 5), (El::Si, 8), (El::Ca, 2)],
        // ds62 `mt`, line 708: Fe3O4.
        Phase::Magnetite => &[(El::O, 4), (El::Fe, 3)],
        // ds62 `ilm`, line 684: FeTiO3.
        Phase::Ilmenite => &[(El::O, 3), (El::Ti, 1), (El::Fe, 1)],
        // ds62 `hem`, line 660: Fe2O3.
        Phase::Hematite => &[(El::O, 3), (El::Fe, 2)],
        // ds62 `gth`, line 732: FeO2H = FeO(OH).
        Phase::Goethite => &[(El::H, 1), (El::O, 2), (El::Fe, 1)],
        // judgment: ideal formula, not from a read source. Al(OH)3, as
        // AlO3H3. ds62 has no gibbsite (only diaspore AlO(OH)); the formula
        // weight R&H print for gibbsite (78.004, Table 2) matches it.
        Phase::Gibbsite => &[(El::H, 3), (El::O, 3), (El::Al, 1)],
        // ds62 `kao`, line 496: Al2Si2O9H4 = Al2Si2O5(OH)4.
        Phase::Kaolinite => &[(El::H, 4), (El::O, 9), (El::Al, 2), (El::Si, 2)],
        // Palandri & Kharaka 2004 Table 29 footnote e (palandri-kharaka2004.md
        // line 445), verbatim: K0.04Ca0.5(Al2.8Fe0.53Mg0.7)(Si7.65Al0.35)O20(OH)4.
        // Whole-number formula unit = 100 x the printed formula (the smallest
        // multiple, set by the hundredths): K 0.04, Ca 0.5, Al 2.8+0.35 =
        // 3.15, Fe 0.53, Mg 0.7, Si 7.65, O 20+4 = 24, H 4 become
        // K4 Ca50 Al315 Fe53 Mg70 Si765 O2400 H400.
        Phase::Smectite => &[
            (El::H, 400),
            (El::O, 2400),
            (El::Mg, 70),
            (El::Al, 315),
            (El::Si, 765),
            (El::K, 4),
            (El::Ca, 50),
            (El::Fe, 53),
        ],
        // judgment: ideal formula, not from a read source. Illite is only a
        // reference title in Palandri & Kharaka and in no other read source.
        // The textbook illite K0.65Al2.0[Al0.65Si3.35O10](OH)2, times 20:
        // K13 Al53 Si67 O240 H40.
        Phase::Illite => &[(El::H, 40), (El::O, 240), (El::Al, 53), (El::Si, 67), (El::K, 13)],
        // ds62 `cc`, line 736: CaCO3.
        Phase::Calcite => &[(El::C, 1), (El::O, 3), (El::Ca, 1)],
        // ds62 `arag`, line 740: CaO3C = CaCO3.
        Phase::Aragonite => &[(El::C, 1), (El::O, 3), (El::Ca, 1)],
        // ds62 `dol`, line 756: CaMgO6C2 = CaMg(CO3)2.
        Phase::Dolomite => &[(El::C, 2), (El::O, 6), (El::Mg, 1), (El::Ca, 1)],
        // judgment: ideal formula, not from a read source. CaSO4.2H2O as
        // CaSO6H4. ds62 has no gypsum; R&H's printed weight (172.172, Table 2)
        // matches it.
        Phase::Gypsum => &[(El::H, 4), (El::O, 6), (El::S, 1), (El::Ca, 1)],
        // ds62 `any`, line 792: CaSO4.
        Phase::Anhydrite => &[(El::O, 4), (El::S, 1), (El::Ca, 1)],
        // ds62 `hlt`, line 768: NaCl.
        Phase::Halite => &[(El::Na, 1), (El::Cl, 1)],
        // ds62 `syv`, line 764: KCl.
        Phase::Sylvite => &[(El::Cl, 1), (El::K, 1)],
        // ds62 `pyr`, line 772: FeS2.
        Phase::Pyrite => &[(El::S, 2), (El::Fe, 1)],
        // judgment: ideal formula, not from a read source. Hydroxylapatite
        // Ca5(PO4)3(OH) = Ca5P3O13H; R&H's printed weight for it (502.311,
        // Table 2) matches. Not fluorapatite: El has no fluorine.
        Phase::Apatite => &[(El::H, 1), (El::O, 13), (El::P, 3), (El::Ca, 5)],
        // judgment: ideal formula, not from a read source. Organic matter as
        // the carbohydrate unit CH2O (carbon at oxidation state 0).
        Phase::Organic => &[(El::H, 2), (El::C, 1), (El::O, 1)],
        // llnl.dat Montmor-Ca, lines 13860-13861:
        // Ca.165Mg.33Al1.67Si4O10(OH)2. Whole-number formula unit = 200 x the
        // printed formula (the smallest multiple, set by the thousandths of
        // Ca: .165 x 200 = 33): Ca 33, Mg 66, Al 334, Si 800, O 2000 + 400 =
        // 2400, H 400.
        Phase::MontmorCa => &[(El::H, 400), (El::O, 2400), (El::Mg, 66), (El::Al, 334), (El::Si, 800), (El::Ca, 33)],
        // llnl.dat Analcime, lines 10056-10057: Na.96Al.96Si2.04O6:H2O. Whole-
        // number formula unit = 25 x the printed formula (the hundredths:
        // .96 x 25 = 24, 2.04 x 25 = 51): Na 24, Al 24, Si 51, O 150 + 25 =
        // 175, H 50. (R&H's analcime, NaAlSi2O6.H2O, is the ideal one.)
        Phase::Analcime => &[(El::H, 50), (El::O, 175), (El::Na, 24), (El::Al, 24), (El::Si, 51)],
        // pitzer.dat line 320: Na2Ca(SO4)2.
        Phase::Glauberite => &[(El::O, 8), (El::Na, 2), (El::S, 2), (El::Ca, 1)],
        // pitzer.dat line 404: K2MgCa2(SO4)4:2H2O.
        Phase::Polyhalite => &[(El::H, 4), (El::O, 18), (El::Mg, 1), (El::S, 4), (El::K, 2), (El::Ca, 2)],
        // pitzer.dat line 303: MgSO4:7H2O.
        Phase::Epsomite => &[(El::H, 14), (El::O, 11), (El::Mg, 1), (El::S, 1)],
        // pitzer.dat line 340: MgSO4:6H2O.
        Phase::Hexahydrite => &[(El::H, 12), (El::O, 10), (El::Mg, 1), (El::S, 1)],
        // pitzer.dat line 356: MgSO4:H2O.
        Phase::Kieserite => &[(El::H, 2), (El::O, 5), (El::Mg, 1), (El::S, 1)],
        // pitzer.dat line 267: KMgCl3:6H2O.
        Phase::Carnallite => &[(El::H, 12), (El::O, 6), (El::Mg, 1), (El::Cl, 3), (El::K, 1)],
        // pitzer.dat line 243: MgCl2:6H2O.
        Phase::Bischofite => &[(El::H, 12), (El::O, 6), (El::Mg, 1), (El::Cl, 2)],
        // pitzer.dat line 350: KMgClSO4:3H2O.
        Phase::Kainite => &[(El::H, 6), (El::O, 7), (El::Mg, 1), (El::S, 1), (El::Cl, 1), (El::K, 1)],
        // llnl.dat Pyrrhotite, lines 15075-15076: FeS + H+ = Fe+2 + HS-. The
        // file writes the stoichiometric monosulphide (R&H's Fe7S8 pyrrhotite
        // is Fe0.875S, a different formula).
        Phase::Pyrrhotite => &[(El::S, 1), (El::Fe, 1)],
        // ds62 `py`, line 76: Mg3Al2Si3O12.
        Phase::Pyrope => &[(El::O, 12), (El::Mg, 3), (El::Al, 2), (El::Si, 3)],
        // ds62 `alm`, line 80: Fe3Al2Si3O12.
        Phase::Almandine => &[(El::O, 12), (El::Al, 2), (El::Si, 3), (El::Fe, 3)],
        // ds62 `gr`, line 88: Ca3Al2Si3O12.
        Phase::Grossular => &[(El::O, 12), (El::Al, 2), (El::Si, 3), (El::Ca, 3)],
        // ds62 `andr`, line 92: Ca3Fe3+2Si3O12.
        Phase::Andradite => &[(El::O, 12), (El::Si, 3), (El::Ca, 3), (El::Fe, 2)],
        // ds62 `and`, line 116: Al2SiO5.
        Phase::Andalusite => &[(El::O, 5), (El::Al, 2), (El::Si, 1)],
        // ds62 `ky`, line 120: Al2SiO5.
        Phase::Kyanite => &[(El::O, 5), (El::Al, 2), (El::Si, 1)],
        // ds62 `sill`, line 124: Al2SiO5.
        Phase::Sillimanite => &[(El::O, 5), (El::Al, 2), (El::Si, 1)],
        // ds62 `zo`, line 172: Ca2Al3Si3O12(OH).
        Phase::Zoisite => &[(El::H, 1), (El::O, 13), (El::Al, 3), (El::Si, 3), (El::Ca, 2)],
        // ds62 `cz`, line 176: Ca2Al3Si3O12(OH).
        Phase::Clinozoisite => &[(El::H, 1), (El::O, 13), (El::Al, 3), (El::Si, 3), (El::Ca, 2)],
        // ds62 `ep`, line 180: Ca2Al2Fe3+Si3O12(OH).
        Phase::Epidote => &[(El::H, 1), (El::O, 13), (El::Al, 2), (El::Si, 3), (El::Ca, 2), (El::Fe, 1)],
        // ds62 `fep`, line 184: Ca2AlFe3+2Si3O12(OH), the iron end-member of epidote.
        Phase::FerricEpidote => &[(El::H, 1), (El::O, 13), (El::Al, 1), (El::Si, 3), (El::Ca, 2), (El::Fe, 2)],
        // ds62 `law`, line 192: CaAl2Si2O7(OH)2.H2O.
        Phase::Lawsonite => &[(El::H, 4), (El::O, 10), (El::Al, 2), (El::Si, 2), (El::Ca, 1)],
        // ds62 `pre`, line 500: Ca2Al2Si3O10(OH)2.
        Phase::Prehnite => &[(El::H, 2), (El::O, 12), (El::Al, 2), (El::Si, 3), (El::Ca, 2)],
        // ds62 `fpre`, line 504: Ca2AlFe3+Si3O10(OH)2.
        Phase::FerricPrehnite => &[(El::H, 2), (El::O, 12), (El::Al, 1), (El::Si, 3), (El::Ca, 2), (El::Fe, 1)],
        // ds62 `mpm`, line 196: Ca4MgAl5Si6O21(OH)7, the MgAl end-member.
        Phase::Pumpellyite => &[(El::H, 7), (El::O, 28), (El::Mg, 1), (El::Al, 5), (El::Si, 6), (El::Ca, 4)],
        // ds62 `fpm`, line 200: Ca4FeAl5Si6O21(OH)7, the FeAl end-member.
        Phase::FePumpellyite => &[(El::H, 7), (El::O, 28), (El::Al, 5), (El::Si, 6), (El::Ca, 4), (El::Fe, 1)],
        // ds62 `jd`, line 288: NaAlSi2O6.
        Phase::Jadeite => &[(El::O, 6), (El::Na, 1), (El::Al, 1), (El::Si, 2)],
        // ds62 `acm`, line 292: NaFe3+Si2O6.
        Phase::Acmite => &[(El::O, 6), (El::Na, 1), (El::Si, 2), (El::Fe, 1)],
        // ds62 `wo`, line 316: CaSiO3.
        Phase::Wollastonite => &[(El::O, 3), (El::Si, 1), (El::Ca, 1)],
        // ds62 `cats`, line 300: CaAl2SiO6.
        Phase::CaTschermak => &[(El::O, 6), (El::Al, 2), (El::Si, 1), (El::Ca, 1)],
        // ds62 `gl`, line 344: Na2Mg3Al2Si8O22(OH)2.
        Phase::Glaucophane => &[(El::H, 2), (El::O, 24), (El::Na, 2), (El::Mg, 3), (El::Al, 2), (El::Si, 8)],
        // ds62 `fgl`, line 348: Na2Fe2+3Al2Si8O22(OH)2.
        Phase::FerroGlaucophane => &[(El::H, 2), (El::O, 24), (El::Na, 2), (El::Al, 2), (El::Si, 8), (El::Fe, 3)],
        // ds62 `parg`, line 340: NaCa2Mg4Al3Si6O22(OH)2.
        Phase::Pargasite => &[(El::H, 2), (El::O, 24), (El::Na, 1), (El::Mg, 4), (El::Al, 3), (El::Si, 6), (El::Ca, 2)],
        // ds62 `ts`, line 336: Ca2Mg3Al4Si6O22(OH)2.
        Phase::Tschermakite => &[(El::H, 2), (El::O, 24), (El::Mg, 3), (El::Al, 4), (El::Si, 6), (El::Ca, 2)],
        // ds62 `fact`, line 332: Ca2Fe2+5Si8O22(OH)2.
        Phase::FerroActinolite => &[(El::H, 2), (El::O, 24), (El::Si, 8), (El::Ca, 2), (El::Fe, 5)],
        // ds62 `rieb`, line 352: Na2Fe2+3Fe3+2Si8O22(OH)2.
        Phase::Riebeckite => &[(El::H, 2), (El::O, 24), (El::Na, 2), (El::Si, 8), (El::Fe, 5)],
        // ds62 `anth`, line 356: Mg7Si8O22(OH)2.
        Phase::Anthophyllite => &[(El::H, 2), (El::O, 24), (El::Mg, 7), (El::Si, 8)],
        // ds62 `grun`, line 368: Fe2+7Si8O22(OH)2.
        Phase::Grunerite => &[(El::H, 2), (El::O, 24), (El::Si, 8), (El::Fe, 7)],
        // ds62 `pa`, line 412: NaAl3Si3O10(OH)2.
        Phase::Paragonite => &[(El::H, 2), (El::O, 12), (El::Na, 1), (El::Al, 3), (El::Si, 3)],
        // ds62 `ma`, line 416: CaAl4Si2O10(OH)2.
        Phase::Margarite => &[(El::H, 2), (El::O, 12), (El::Al, 4), (El::Si, 2), (El::Ca, 1)],
        // ds62 `east`, line 432: KMg2Al3Si2O10(OH)2.
        Phase::Eastonite => &[(El::H, 2), (El::O, 12), (El::Mg, 2), (El::Al, 3), (El::Si, 2), (El::K, 1)],
        // ds62 `cel`, line 404: KMgAlSi4O10(OH)2.
        Phase::Celadonite => &[(El::H, 2), (El::O, 12), (El::Mg, 1), (El::Al, 1), (El::Si, 4), (El::K, 1)],
        // ds62 `fcel`, line 408: KFeAlSi4O10(OH)2.
        Phase::FerroCeladonite => &[(El::H, 2), (El::O, 12), (El::Al, 1), (El::Si, 4), (El::K, 1), (El::Fe, 1)],
        // ds62 `clin`, line 440: Mg5Al2Si3O10(OH)8.
        Phase::Clinochlore => &[(El::H, 8), (El::O, 18), (El::Mg, 5), (El::Al, 2), (El::Si, 3)],
        // ds62 `daph`, line 452: Fe5Al2Si3O10(OH)8.
        Phase::Daphnite => &[(El::H, 8), (El::O, 18), (El::Al, 2), (El::Si, 3), (El::Fe, 5)],
        // ds62 `ames`, line 444: Mg4Al4Si2O10(OH)8.
        Phase::Amesite => &[(El::H, 8), (El::O, 18), (El::Mg, 4), (El::Al, 4), (El::Si, 2)],
        // ds62 `sud`, line 460: Mg2Al4Si3O10(OH)8.
        Phase::Sudoite => &[(El::H, 8), (El::O, 18), (El::Mg, 2), (El::Al, 4), (El::Si, 3)],
        // ds62 `ta`, line 472: Mg3Si4O10(OH)2.
        Phase::Talc => &[(El::H, 2), (El::O, 12), (El::Mg, 3), (El::Si, 4)],
        // ds62 `fta`, line 476: Fe3Si4O10(OH)2.
        Phase::FeTalc => &[(El::H, 2), (El::O, 12), (El::Si, 4), (El::Fe, 3)],
        // ds62 `prl`, line 468: Al2Si4O10(OH)2.
        Phase::Pyrophyllite => &[(El::H, 2), (El::O, 12), (El::Al, 2), (El::Si, 4)],
        // ds62 `chr`, line 508: Mg3Si2O5(OH)4.
        Phase::Chrysotile => &[(El::H, 4), (El::O, 9), (El::Mg, 3), (El::Si, 2)],
        // ds62 `liz`, line 512: Mg3Si2O5(OH)4.
        Phase::Lizardite => &[(El::H, 4), (El::O, 9), (El::Mg, 3), (El::Si, 2)],
        // ds62 `atg`, line 528: Mg48Si34O85(OH)62.
        Phase::Antigorite => &[(El::H, 62), (El::O, 147), (El::Mg, 48), (El::Si, 34)],
        // ds62 `br`, line 724: Mg(OH)2.
        Phase::Brucite => &[(El::H, 2), (El::O, 2), (El::Mg, 1)],
        // ds62 `abh`, line 536: NaAlSi3O8, the disordered polymorph.
        Phase::AlbiteHigh => &[(El::O, 8), (El::Na, 1), (El::Al, 1), (El::Si, 3)],
        // ds62 `coe`, line 576: SiO2.
        Phase::Coesite => &[(El::O, 2), (El::Si, 1)],
        // ds62 `lmt`, line 616: CaAl2Si4O12.4H2O.
        Phase::Laumontite => &[(El::H, 8), (El::O, 16), (El::Al, 2), (El::Si, 4), (El::Ca, 1)],
        // ds62 `heu`, line 620: CaAl2Si7O18.6H2O.
        Phase::Heulandite => &[(El::H, 12), (El::O, 24), (El::Al, 2), (El::Si, 7), (El::Ca, 1)],
        // ds62 `stlb`, line 624: CaAl2Si7O18.7H2O.
        Phase::Stilbite => &[(El::H, 14), (El::O, 25), (El::Al, 2), (El::Si, 7), (El::Ca, 1)],
        // ds62 `wrk`, line 612: CaAl2Si4O12.2H2O.
        Phase::Wairakite => &[(El::H, 4), (El::O, 14), (El::Al, 2), (El::Si, 4), (El::Ca, 1)],
        // ds62 `anl`, line 628: NaAlSi2O6.H2O.
        Phase::Analcite => &[(El::H, 2), (El::O, 7), (El::Na, 1), (El::Al, 1), (El::Si, 2)],
        // ds62 `ru`, line 636: TiO2.
        Phase::Rutile => &[(El::O, 2), (El::Ti, 1)],
        // ds62 `sph`, line 244: CaTiSiO5, sphene.
        Phase::Titanite => &[(El::O, 5), (El::Si, 1), (El::Ca, 1), (El::Ti, 1)],
        // ds62 `cor`, line 652: Al2O3.
        Phase::Corundum => &[(El::O, 3), (El::Al, 2)],
        // ds62 `per`, line 640: MgO.
        Phase::Periclase => &[(El::O, 1), (El::Mg, 1)],
        // ds62 `sp`, line 700: MgAl2O4.
        Phase::Spinel => &[(El::O, 4), (El::Mg, 1), (El::Al, 2)],
        // ds62 `herc`, line 704: FeAl2O4.
        Phase::Hercynite => &[(El::O, 4), (El::Al, 2), (El::Fe, 1)],
        // ds62 `dsp`, line 728: AlO(OH).
        Phase::Diaspore => &[(El::H, 1), (El::O, 2), (El::Al, 1)],
        // ds62 `mag`, line 744: MgCO3.
        Phase::Magnesite => &[(El::C, 1), (El::O, 3), (El::Mg, 1)],
        // ds62 `sid`, line 748: FeCO3.
        Phase::Siderite => &[(El::C, 1), (El::O, 3), (El::Fe, 1)],
        // ds62 `ank`, line 760: CaFe(CO3)2.
        Phase::Ankerite => &[(El::C, 2), (El::O, 6), (El::Ca, 1), (El::Fe, 1)],
        // ds62 `ne`, line 584: NaAlSiO4.
        Phase::Nepheline => &[(El::O, 4), (El::Na, 1), (El::Al, 1), (El::Si, 1)],
        // ds62 `lc`, line 604: KAlSi2O6.
        Phase::Leucite => &[(El::O, 6), (El::Al, 1), (El::Si, 2), (El::K, 1)],
        // llnl.dat `Greenalite`, line 12611: Fe3Si2O5(OH)4.
        Phase::Greenalite => &[(El::H, 4), (El::O, 9), (El::Si, 2), (El::Fe, 3)],
        // ds62 `rhc`, line 752: MnCO3.
        Phase::Rhodochrosite => &[(El::C, 1), (El::O, 3), (El::Mn, 1)],
    }
}

/// The standard atomic weight in g/mol (`oxide::aw`, CIAAW abridged 2024), or
/// `None` for helium and neon, whose weights no read source gives (and which
/// no phase holds).
pub const fn atomic_weight(e: El) -> Option<f64> {
    Some(match e {
        El::H => aw::H,
        El::C => aw::C,
        El::N => aw::N,
        El::O => aw::O,
        El::Na => aw::NA,
        El::Mg => aw::MG,
        El::Al => aw::AL,
        El::Si => aw::SI,
        El::P => aw::P,
        El::S => aw::S,
        El::Cl => aw::CL,
        El::Ar => aw::AR,
        El::K => aw::K,
        El::Ca => aw::CA,
        El::Ti => aw::TI,
        El::Cr => aw::CR,
        El::Mn => aw::MN,
        El::Fe => aw::FE,
        El::Ni => aw::NI,
        El::Th => aw::TH,
        El::U => aw::U,
        El::Li => aw::LI,
        El::Be => aw::BE,
        El::B => aw::B,
        El::F => aw::F,
        El::Co => aw::CO,
        El::Cu => aw::CU,
        El::Zn => aw::ZN,
        El::Zr => aw::ZR,
        El::Ag => aw::AG,
        El::Sn => aw::SN,
        El::Au => aw::AU,
        El::Pb => aw::PB,
        El::He | El::Ne => return None,
    })
}

/// Molar mass of one formula unit, g/mol.
pub fn molar_mass(p: Phase) -> f64 {
    formula(p)
        .iter()
        .map(|&(e, n)| n as f64 * atomic_weight(e).expect("a phase holds only elements with a read atomic weight"))
        .sum()
}

/// Molar volume of one formula unit at 298 K and 1 bar, cm3/mol. ds62 first
/// (`molar-volumes.md` Table 1: the file's J/bar x 10); R&H V298 (Table 2)
/// where ds62 lacks the phase; `None` where neither read source has it.
pub const fn molar_volume(p: Phase) -> Option<f64> {
    Some(match p {
        Phase::Forsterite => 43.66,   // ds62 fo, line 4
        Phase::Fayalite => 46.31,     // ds62 fa, line 8
        Phase::Enstatite => 62.62,    // ds62 en, line 256 (per Mg2Si2O6)
        Phase::Ferrosilite => 65.92,  // ds62 fs, line 272 (per Fe2Si2O6)
        Phase::Diopside => 66.19,     // ds62 di, line 280
        Phase::Hedenbergite => 67.95, // ds62 hed, line 284
        Phase::Albite => 100.67,      // ds62 ab (low), line 532
        Phase::Anorthite => 100.79,   // ds62 an, line 548
        Phase::KFeldspar => 108.71,   // ds62 mic, line 540
        Phase::Quartz => 22.69,       // ds62 q, line 564
        Phase::Muscovite => 140.83,   // ds62 mu, line 400
        Phase::Phlogopite => 149.64,  // ds62 phl, line 420
        Phase::Annite => 154.32,      // ds62 ann, line 424
        Phase::Tremolite => 272.70,   // ds62 tr, line 328
        Phase::Magnetite => 44.52,    // ds62 mt, line 708
        Phase::Ilmenite => 31.69,     // ds62 ilm, line 684
        Phase::Hematite => 30.27,     // ds62 hem, line 660
        Phase::Goethite => 20.82,     // ds62 gth, line 732
        Phase::Gibbsite => 31.96,     // R&H Table 2 (ds62 has no gibbsite)
        Phase::Kaolinite => 99.34,    // ds62 kao, line 496
        Phase::Calcite => 36.89,      // ds62 cc, line 736
        Phase::Aragonite => 34.15,    // ds62 arag, line 740
        Phase::Dolomite => 64.29,     // ds62 dol, line 756
        Phase::Gypsum => 74.69,       // R&H Table 2 (ds62 has no gypsum)
        Phase::Anhydrite => 45.94,    // ds62 any, line 792
        Phase::Halite => 27.02,       // ds62 hlt, line 768
        Phase::Sylvite => 37.52,      // ds62 syv, line 764
        Phase::Pyrite => 23.94,       // ds62 pyr, line 772
        // R&H Table 2 TROILITE, FeS (robie-hemingway.txt line 844, formula
        // weight 87.913, V 18.20): the volume of the stoichiometric FeS the
        // LLNL entry writes. ds62 has no pyrrhotite or troilite.
        Phase::Pyrrhotite => 18.20,
        Phase::Apatite => 159.60,     // R&H Table 2, hydroxylapatite (ds62 has no apatite)
        Phase::Epsomite => 146.80,    // R&H Table 2, robie-hemingway.txt line 1685 (ds62 has none)
        Phase::Pyrope => 113.13, // ds62 py, line 76
        Phase::Almandine => 115.25, // ds62 alm, line 80
        Phase::Grossular => 125.35, // ds62 gr, line 88
        Phase::Andradite => 132.04, // ds62 andr, line 92
        Phase::Andalusite => 51.53, // ds62 and, line 116
        Phase::Kyanite => 44.14, // ds62 ky, line 120
        Phase::Sillimanite => 49.86, // ds62 sill, line 124
        Phase::Zoisite => 135.75, // ds62 zo, line 172
        Phase::Clinozoisite => 136.30, // ds62 cz, line 176
        Phase::Epidote => 139.20, // ds62 ep, line 180
        Phase::FerricEpidote => 142.10, // ds62 fep, line 184
        Phase::Lawsonite => 101.32, // ds62 law, line 192
        Phase::Prehnite => 140.26, // ds62 pre, line 500
        Phase::FerricPrehnite => 148.00, // ds62 fpre, line 504
        Phase::Pumpellyite => 295.50, // ds62 mpm, line 196
        Phase::FePumpellyite => 296.80, // ds62 fpm, line 200
        Phase::Jadeite => 60.40, // ds62 jd, line 288
        Phase::Acmite => 64.59, // ds62 acm, line 292
        Phase::Wollastonite => 39.93, // ds62 wo, line 316
        Phase::CaTschermak => 63.56, // ds62 cats, line 300
        Phase::Glaucophane => 259.80, // ds62 gl, line 344
        Phase::FerroGlaucophane => 265.90, // ds62 fgl, line 348
        Phase::Pargasite => 271.90, // ds62 parg, line 340
        Phase::Tschermakite => 268.00, // ds62 ts, line 336
        Phase::FerroActinolite => 284.20, // ds62 fact, line 332
        Phase::Riebeckite => 274.90, // ds62 rieb, line 352
        Phase::Anthophyllite => 265.40, // ds62 anth, line 356
        Phase::Grunerite => 278.40, // ds62 grun, line 368
        Phase::Paragonite => 132.11, // ds62 pa, line 412
        Phase::Margarite => 129.64, // ds62 ma, line 416
        Phase::Eastonite => 147.38, // ds62 east, line 432
        Phase::Celadonite => 139.57, // ds62 cel, line 404
        Phase::FerroCeladonite => 140.70, // ds62 fcel, line 408
        Phase::Clinochlore => 211.40, // ds62 clin, line 440
        Phase::Daphnite => 216.20, // ds62 daph, line 452
        Phase::Amesite => 207.10, // ds62 ames, line 444
        Phase::Sudoite => 203.00, // ds62 sud, line 460
        Phase::Talc => 136.65, // ds62 ta, line 472
        Phase::FeTalc => 142.25, // ds62 fta, line 476
        Phase::Pyrophyllite => 128.04, // ds62 prl, line 468
        Phase::Chrysotile => 107.46, // ds62 chr, line 508
        Phase::Lizardite => 106.45, // ds62 liz, line 512
        Phase::Antigorite => 1754.80, // ds62 atg, line 528
        Phase::Brucite => 24.63, // ds62 br, line 724
        Phase::AlbiteHigh => 101.05, // ds62 abh, line 536
        Phase::Coesite => 20.64, // ds62 coe, line 576
        Phase::Laumontite => 203.70, // ds62 lmt, line 616
        Phase::Heulandite => 317.00, // ds62 heu, line 620
        Phase::Stilbite => 328.70, // ds62 stlb, line 624
        Phase::Wairakite => 190.40, // ds62 wrk, line 612
        Phase::Analcite => 97.40, // ds62 anl, line 628
        Phase::Rutile => 18.82, // ds62 ru, line 636
        Phase::Titanite => 55.65, // ds62 sph, line 244
        Phase::Corundum => 25.58, // ds62 cor, line 652
        Phase::Periclase => 11.25, // ds62 per, line 640
        Phase::Spinel => 39.78, // ds62 sp, line 700
        Phase::Hercynite => 40.75, // ds62 herc, line 704
        Phase::Diaspore => 17.86, // ds62 dsp, line 728
        Phase::Magnesite => 28.03, // ds62 mag, line 744
        Phase::Siderite => 29.43, // ds62 sid, line 748
        Phase::Ankerite => 66.06, // ds62 ank, line 760
        Phase::Nepheline => 54.19, // ds62 ne, line 584
        Phase::Leucite => 88.26, // ds62 lc, line 604
        // Handbook of Mineralogy, greenalite: "a = 5.54 b = 9.55 c = 7.44 β = 104°20' Z = 2" (`anoxic2-fe-silicates.md` s.8), abc sin(beta)
        // = 381.4 A3 per two formula units. judgment: the natural cell (Fe-poor, some Fe3+) taken for the ideal Fe3Si2O5(OH)4.
        Phase::Greenalite => 114.83,
        Phase::Rhodochrosite => 31.07, // ds62 rhc, line 752
        // No volume in ds62 or R&H Table 2: not invented. Montmor-Ca and
        // Analcime are LLNL's compositions (R&H's analcime, 97.4 cm3, is the
        // ideal NaAlSi2O6.H2O, a different unit); the other salts are in
        // neither source.
        Phase::Opal
        | Phase::Smectite
        | Phase::Illite
        | Phase::Organic
        | Phase::MontmorCa
        | Phase::Analcime
        | Phase::Glauberite
        | Phase::Polyhalite
        | Phase::Hexahydrite
        | Phase::Kieserite
        | Phase::Carnallite
        | Phase::Bischofite
        | Phase::Kainite => return None,
    })
}

/// Density of the phase, g/cm3 (molar mass over molar volume), where it has a
/// molar volume.
pub fn density(p: Phase) -> Option<f64> {
    molar_volume(p).map(|v| molar_mass(p) / v)
}

/// How many of the formula's iron atoms are Fe3+ (the rest are Fe2+).
/// Magnetite Fe3O4 = one Fe2+ and two Fe3+; hematite and goethite are all
/// Fe3+; the other iron phases are all Fe2+.
pub const fn ferric(p: Phase) -> u32 {
    match p {
        Phase::Magnetite => 2,
        Phase::Hematite => 2,
        Phase::Goethite => 1,
        // judgment: of the smectite's 53 iron atoms, 45 Fe3+ and 8 Fe2+. The
        // printed formula does not balance with one iron valence (all Fe3+
        // leaves +8 per 100 units, all Fe2+ leaves -45), so the split that
        // balances it exactly is used.
        Phase::Smectite => 45,
        // The metamorphic end-members that hold Fe3+: the count that makes the
        // ds62 formula balance with every other iron Fe2+ (the tests prove it).
        Phase::Andradite => 2,
        Phase::Epidote => 1,
        Phase::FerricEpidote => 2,
        Phase::FerricPrehnite => 1,
        Phase::Acmite => 1,
        Phase::Riebeckite => 2,
        _ => 0,
    }
}

/// Net charge of one formula unit from standard oxidation states: H +1, C +4
/// (organic: 0), O -2, Na +1, Mg +2, Al +3, Si +4, P +5, S -1 in pyrite and
/// +6 in the sulphates and -2 in pyrrhotite, Cl -1, K +1, Ca +2, Ti +4, Fe +2 or +3 as `ferric`
/// says. Zero for every phase (the tests prove it).
pub fn charge_balance(p: Phase) -> i32 {
    let mut q = 0i32;
    for &(e, n) in formula(p) {
        let n = n as i32;
        q += match e {
            El::H => n,
            El::C => {
                if p == Phase::Organic {
                    0
                } else {
                    4 * n
                }
            }
            El::O => -2 * n,
            El::Na | El::K => n,
            // (Mn: rhodochrosite's Mn(II), the one phase that holds it)
            El::Mg | El::Ca | El::Mn => 2 * n,
            El::Al => 3 * n,
            El::Si | El::Ti => 4 * n,
            El::P => 5 * n,
            El::S => {
                if p == Phase::Pyrite {
                    -n
                } else if p == Phase::Pyrrhotite {
                    -2 * n
                } else {
                    6 * n
                }
            }
            El::Cl => -n,
            El::Fe => {
                let f3 = ferric(p) as i32;
                3 * f3 + 2 * (n - f3)
            }
            El::He
            | El::N
            | El::Ne
            | El::Ar
            | El::Cr
            | El::Ni
            | El::Th
            | El::U
            | El::Li
            | El::Be
            | El::B
            | El::F
            | El::Co
            | El::Cu
            | El::Zn
            | El::Zr
            | El::Ag
            | El::Sn
            | El::Au
            | El::Pb => {
                unreachable!("no phase holds this element")
            }
        };
    }
    q
}

#[cfg(test)]
#[path = "../../../tests/world/chem/phase__tests.rs"]
mod tests;
