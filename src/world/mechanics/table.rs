//! The mineral table: one row per phase of `chem::phase`, in the phase table's order. GENERATED from the read sources by
//! the script kept beside the evidence (`target/planet-cache/mech/gen_table.py`); every value's source is the row's `basis` letters and
//! `docs/WORLD-MECHANICS.md` (section "The mineral table"). Do not edit by hand.

use super::{Break, Class, Row};
use crate::world::chem::phase::Phase;

#[rustfmt::skip]
pub const TABLE: [Row; 109] = [
    Row { phase: Phase::Forsterite, mohs: (7.0, 7.0), mohs_read: true, k_gpa: 127.3, g_gpa: 81.6, k_basis: "HA04", g_basis: "HA04", cond: 4.435, cond_basis: b'R', cp: [233.3, 0.001494, -603800.0, -1869.7], cp_basis: "HP11", t_break_c: (1890.0, 1890.0, true), class: Class::Mafic },
    Row { phase: Phase::Fayalite, mohs: (6.5, 7.0), mohs_read: true, k_gpa: 136.7, g_gpa: 51.0, k_basis: "HA04", g_basis: "HA04", cond: 3.8074, cond_basis: b'R', cp: [201.1, 0.01733, -1960600.0, -900.9], cp_basis: "HP11", t_break_c: (1205.0, 1217.0, true), class: Class::Mafic },
    Row { phase: Phase::Enstatite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 105.8, g_gpa: 76.8, k_basis: "HA04", g_basis: "HA04", cond: 4.9371, cond_basis: b'R', cp: [356.2, -0.00299, -596900.0, -3185.3], cp_basis: "HP11", t_break_c: (1557.0, 1557.0, true), class: Class::Mafic },
    Row { phase: Phase::Ferrosilite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 100.168, g_gpa: 52.0, k_basis: "HA04", g_basis: "HA04", cond: 4.0585, cond_basis: b'J', cp: [398.7, -0.006579, 1290100.0, -4058.0], cp_basis: "HP11", t_break_c: (1177.0, 1177.0, false), class: Class::Mafic },
    Row { phase: Phase::Diopside, mohs: (5.5, 6.5), mohs_read: true, k_gpa: 113.0, g_gpa: 64.9, k_basis: "HA04", g_basis: "HA04", cond: 4.3932, cond_basis: b'R', cp: [314.5, 4.1e-05, -2745900.0, -2020.1], cp_basis: "HP11", t_break_c: (1391.0, 1395.0, true), class: Class::Mafic },
    Row { phase: Phase::Hedenbergite, mohs: (5.5, 6.5), mohs_read: true, k_gpa: 119.2, g_gpa: 61.0, k_basis: "HA04", g_basis: "HA04", cond: 4.1422, cond_basis: b'J', cp: [340.2, 0.000812, -1047800.0, -2646.7], cp_basis: "HP11", t_break_c: (965.0, 965.0, true), class: Class::Mafic },
    Row { phase: Phase::Albite, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 57.76, g_gpa: 29.782, k_basis: "HA04", g_basis: "HA04", cond: 2.343, cond_basis: b'R', cp: [452.0, -0.013364, -1275900.0, -3953.6], cp_basis: "HP11", t_break_c: (1100.0, 1120.0, true), class: Class::Feldspar },
    Row { phase: Phase::Anorthite, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 81.86, g_gpa: 36.048, k_basis: "HA04", g_basis: "HA04", cond: 1.6736, cond_basis: b'R', cp: [370.5, 0.01001, -4339100.0, -1960.6], cp_basis: "HP11", t_break_c: (1550.0, 1557.0, true), class: Class::Feldspar },
    Row { phase: Phase::KFeldspar, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 58.3, g_gpa: 28.1, k_basis: "HA04", g_basis: "HA04", cond: 2.343, cond_basis: b'R', cp: [448.8, -0.010075, -1007300.0, -3973.1], cp_basis: "HP11", t_break_c: (1150.0, 1150.0, true), class: Class::Feldspar },
    Row { phase: Phase::Quartz, mohs: (7.0, 7.0), mohs_read: true, k_gpa: 37.12, g_gpa: 44.8, k_basis: "HA04", g_basis: "HA04", cond: 7.5312, cond_basis: b'R', cp: [92.9, -0.000642, -714900.0, -716.1], cp_basis: "HP11", t_break_c: (1723.0, 1723.0, true), class: Class::Quartz },
    Row { phase: Phase::Opal, mohs: (5.5, 6.0), mohs_read: true, k_gpa: 37.12, g_gpa: 44.8, k_basis: "proxy:Quartz", g_basis: "proxy:Quartz", cond: 1.3807, cond_basis: b'R', cp: [92.9, -0.000642, -714900.0, -716.1], cp_basis: "proxy:Quartz", t_break_c: (1713.0, 1713.0, false), class: Class::Quartz },
    Row { phase: Phase::Muscovite, mohs: (2.5, 4.0), mohs_read: true, k_gpa: 49.0, g_gpa: 29.541, k_basis: "HA04", g_basis: "HA04", cond: 2.7614, cond_basis: b'D', cp: [756.4, -0.01984, -2170000.0, -6979.2], cp_basis: "HP11", t_break_c: (650.0, 920.0, true), class: Class::Sheet },
    Row { phase: Phase::Phlogopite, mohs: (2.0, 3.0), mohs_read: true, k_gpa: 49.7, g_gpa: 22.94, k_basis: "HA04", g_basis: "HA04", cond: 2.7614, cond_basis: b'D', cp: [770.3, -0.036939, -2328900.0, -6531.6], cp_basis: "HP11", t_break_c: (500.0, 1012.0, true), class: Class::Sheet },
    Row { phase: Phase::Annite, mohs: (2.5, 3.0), mohs_read: true, k_gpa: 49.7, g_gpa: 22.94, k_basis: "HA04", g_basis: "HA04", cond: 2.5104, cond_basis: b'D', cp: [815.7, -0.034861, 19800.0, -7466.7], cp_basis: "HP11", t_break_c: (425.0, 825.0, true), class: Class::Sheet },
    Row { phase: Phase::Tremolite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 85.0, g_gpa: 49.296, k_basis: "HA04", g_basis: "HA04", cond: 4.5606, cond_basis: b'R', cp: [1260.2, 0.00383, -11455000.0, -8237.6], cp_basis: "HP11", t_break_c: (750.0, 1000.0, true), class: Class::Mafic },
    Row { phase: Phase::Magnetite, mohs: (5.5, 6.5), mohs_read: true, k_gpa: 198.0, g_gpa: 102.404, k_basis: "HA04", g_basis: "HA04", cond: 4.6861, cond_basis: b'R', cp: [262.5, -0.007205, -1926200.0, -1655.7], cp_basis: "HP11", t_break_c: (1583.0, 1597.0, true), class: Class::Oxide },
    Row { phase: Phase::Ilmenite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 170.0, g_gpa: 87.923, k_basis: "HP11", g_basis: "nu:oxide", cond: 2.5104, cond_basis: b'R', cp: [138.9, 0.005081, -1288800.0, -463.7], cp_basis: "HP11", t_break_c: (1450.0, 1470.0, true), class: Class::Oxide },
    Row { phase: Phase::Hematite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 223.0, g_gpa: 115.334, k_basis: "HP11", g_basis: "nu:oxide", cond: 10.46, cond_basis: b'R', cp: [163.9, 0.0, -2257200.0, -657.6], cp_basis: "HP11", t_break_c: (1360.0, 1397.0, true), class: Class::Oxide },
    Row { phase: Phase::Goethite, mohs: (5.0, 5.5), mohs_read: true, k_gpa: 250.0, g_gpa: 129.298, k_basis: "HP11", g_basis: "nu:oxide", cond: 2.092, cond_basis: b'J', cp: [139.3, 0.000147, -212700.0, -1077.8], cp_basis: "HP11", t_break_c: (238.0, 500.0, true), class: Class::Earthy },
    Row { phase: Phase::Gibbsite, mohs: (2.5, 3.5), mohs_read: true, k_gpa: 228.0, g_gpa: 117.92, k_basis: "proxy:Diaspore", g_basis: "nu:oxide", cond: 2.092, cond_basis: b'J', cp: [188.67498999799957, 0.011324400330066013, 759901.200240048, -2263.969848969794], cp_basis: "proxy:Diaspore", t_break_c: (180.0, 260.0, true), class: Class::Earthy },
    Row { phase: Phase::Kaolinite, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 64.5, g_gpa: 34.882, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.5104, cond_basis: b'J', cp: [436.7, -0.034295, -4055900.0, -2699.1], cp_basis: "HP11", t_break_c: (400.0, 600.0, true), class: Class::Clay },
    Row { phase: Phase::Smectite, mohs: (1.0, 2.0), mohs_read: true, k_gpa: 37.0, g_gpa: 20.01, k_basis: "proxy:Pyrophyllite", g_basis: "nu:silicate", cond: 2.092, cond_basis: b'J', cp: [164618.50300021094, -9.012154833464702, 262508282.0309291, -1782769.0753849484], cp_basis: "proxy:Pyrophyllite", t_break_c: (400.0, 700.0, false), class: Class::Clay },
    Row { phase: Phase::Illite, mohs: (1.0, 2.0), mohs_read: true, k_gpa: 49.0, g_gpa: 29.541, k_basis: "proxy:Muscovite", g_basis: "proxy:Muscovite", cond: 2.5104, cond_basis: b'J', cp: [14622.9173719505, -0.3835519310675541, -41950992.46051373, -134923.6712352154], cp_basis: "proxy:Muscovite", t_break_c: (600.0, 850.0, true), class: Class::Clay },
    Row { phase: Phase::Calcite, mohs: (3.0, 3.0), mohs_read: true, k_gpa: 73.46, g_gpa: 32.0, k_basis: "HA04", g_basis: "HA04", cond: 3.5982, cond_basis: b'R', cp: [140.9, 0.005029, -950700.0, -858.4], cp_basis: "HP11", t_break_c: (898.0, 898.0, true), class: Class::Limestone },
    Row { phase: Phase::Aragonite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 46.0, g_gpa: 38.5, k_basis: "HA04", g_basis: "HA04", cond: 3.3472, cond_basis: b'J', cp: [167.1, 0.010695, 162000.0, -1564.9], cp_basis: "HP11", t_break_c: (300.0, 425.0, true), class: Class::Limestone },
    Row { phase: Phase::Dolomite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 94.9, g_gpa: 45.0, k_basis: "FMU", g_basis: "FMU", cond: 5.5229, cond_basis: b'R', cp: [358.9, -0.004905, 0.0, -3456.2], cp_basis: "HP11", t_break_c: (500.0, 890.0, true), class: Class::Dolomite },
    Row { phase: Phase::Gypsum, mohs: (1.5, 2.0), mohs_read: true, k_gpa: 36.317, g_gpa: 12.4, k_basis: "RRB58", g_basis: "RRB58", cond: 1.297, cond_basis: b'R', cp: [370.8755768127033, -0.007836548970091194, -818239.209234105, -3223.0017192781074], cp_basis: "proxy:Laumontite", t_break_c: (100.0, 150.0, true), class: Class::Gypsum },
    Row { phase: Phase::Anhydrite, mohs: (3.0, 3.5), mohs_read: true, k_gpa: 59.7, g_gpa: 25.2, k_basis: "RRB58", g_basis: "RRB58", cond: 5.3137, cond_basis: b'R', cp: [128.7, 0.048545, -1223000.0, -560.5], cp_basis: "HP11", t_break_c: (1450.0, 1460.0, true), class: Class::Anhydrite },
    Row { phase: Phase::Halite, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 33.551, g_gpa: 11.3, k_basis: "RRB58", g_basis: "RRB58", cond: 5.7739, cond_basis: b'R', cp: [45.2, 0.01797, 0.0, 0.0], cp_basis: "HP11", t_break_c: (801.0, 801.0, true), class: Class::Salt },
    Row { phase: Phase::Sylvite, mohs: (2.0, 2.0), mohs_read: true, k_gpa: 17.0, g_gpa: 5.793, k_basis: "HP11", g_basis: "nu:halide", cond: 6.527, cond_basis: b'R', cp: [46.2, 0.01797, 0.0, 0.0], cp_basis: "HP11", t_break_c: (770.0, 770.0, true), class: Class::Salt },
    Row { phase: Phase::Pyrite, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 139.5, g_gpa: 72.148, k_basis: "HP11", g_basis: "nu:oxide", cond: 20.5434, cond_basis: b'R', cp: [37.3, 0.026715, -1817000.0, 649.3], cp_basis: "HP11", t_break_c: (540.0, 700.0, true), class: Class::Oxide },
    Row { phase: Phase::Apatite, mohs: (5.0, 5.0), mohs_read: true, k_gpa: 166.028, g_gpa: 109.0, k_basis: "proxy:Grossular", g_basis: "proxy:Grossular", cond: 1.2552, cond_basis: b'R', cp: [698.0807297737107, 0.0, -6444645.612632954, -4463.8136632766555], cp_basis: "proxy:Grossular", t_break_c: (1500.0, 1614.0, true), class: Class::Mafic },
    Row { phase: Phase::Organic, mohs: (1.0, 2.5), mohs_read: false, k_gpa: 4.0, g_gpa: 1.5, k_basis: "judgment", g_basis: "judgment", cond: 0.2092, cond_basis: b'R', cp: [39.0338, 0.0, 0.0, 0.0], cp_basis: "judgment", t_break_c: (250.0, 400.0, false), class: Class::Organic },
    Row { phase: Phase::MontmorCa, mohs: (1.0, 2.0), mohs_read: true, k_gpa: 37.0, g_gpa: 20.01, k_basis: "proxy:Pyrophyllite", g_basis: "nu:silicate", cond: 2.092, cond_basis: b'J', cp: [159394.95507732272, -8.726188056929072, 254178570.81163892, -1726199.6161139912], cp_basis: "proxy:Pyrophyllite", t_break_c: (400.0, 700.0, true), class: Class::Clay },
    Row { phase: Phase::Analcime, mohs: (5.0, 5.5), mohs_read: true, k_gpa: 40.0, g_gpa: 21.632, k_basis: "proxy:Analcite", g_basis: "nu:silicate", cond: 1.3807, cond_basis: b'J', cp: [16023.524435501085, -0.4000776489591235, 231632682.76046893, -228577.38136460882], cp_basis: "proxy:Analcite", t_break_c: (227.0, 227.0, true), class: Class::Feldspar },
    Row { phase: Phase::Glauberite, mohs: (2.5, 3.0), mohs_read: true, k_gpa: 59.7, g_gpa: 25.2, k_basis: "proxy:Anhydrite", g_basis: "proxy:Anhydrite", cond: 2.092, cond_basis: b'J', cp: [262.9797038212349, 0.09919463653459092, -2499022.360321448, -1145.3001087164118], cp_basis: "proxy:Anhydrite", t_break_c: (920.0, 1450.0, false), class: Class::Anhydrite },
    Row { phase: Phase::Polyhalite, mohs: (3.5, 3.5), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.6736, cond_basis: b'J', cp: [1298.7904840252536, -0.027443260937865362, -2865438.8831494595, -11286.814836851394], cp_basis: "proxy:Laumontite", t_break_c: (100.0, 150.0, false), class: Class::Anhydrite },
    Row { phase: Phase::Epsomite, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.2552, cond_basis: b'J', cp: [530.9368968815764, -0.011218622234976511, -1171372.3248942457, -4613.97470867079], cp_basis: "proxy:Laumontite", t_break_c: (150.0, 150.0, true), class: Class::Gypsum },
    Row { phase: Phase::Hexahydrite, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.2552, cond_basis: b'J', cp: [492.12899559977046, -0.01039861671874668, -1085752.919244096, -4276.724319664988], cp_basis: "proxy:Laumontite", t_break_c: (150.0, 200.0, false), class: Class::Gypsum },
    Row { phase: Phase::Kieserite, mohs: (3.5, 3.5), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 2.092, cond_basis: b'J', cp: [298.0894891907404, -0.006298589137597517, -657655.8909933465, -2590.4723746359714], cp_basis: "proxy:Laumontite", t_break_c: (200.0, 200.0, true), class: Class::Anhydrite },
    Row { phase: Phase::Carnallite, mohs: (2.5, 2.5), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.2552, cond_basis: b'J', cp: [598.5292098718195, -0.012646838337265908, -1320496.948323874, -5201.368849988309], cp_basis: "proxy:Laumontite", t_break_c: (117.0, 117.0, false), class: Class::Salt },
    Row { phase: Phase::Bischofite, mohs: (1.0, 2.0), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.2552, cond_basis: b'J', cp: [437.93795676296156, -0.009253567661501181, -966194.6750844972, -3805.790609654997], cp_basis: "proxy:Laumontite", t_break_c: (117.0, 300.0, true), class: Class::Salt },
    Row { phase: Phase::Kainite, mohs: (2.5, 3.0), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "proxy:Laumontite", g_basis: "proxy:Laumontite", cond: 1.6736, cond_basis: b'J', cp: [536.2965448632102, -0.011331870845821908, -1183196.975533023, -4660.55139298089], cp_basis: "proxy:Laumontite", t_break_c: (150.0, 150.0, false), class: Class::Salt },
    Row { phase: Phase::Pyrrhotite, mohs: (3.5, 4.5), mohs_read: true, k_gpa: 139.5, g_gpa: 72.148, k_basis: "proxy:Pyrite", g_basis: "nu:oxide", cond: 3.5146, cond_basis: b'R', cp: [27.331775934647602, 0.019575560163380985, -1331416.5381569625, 475.7780727712249], cp_basis: "proxy:Pyrite", t_break_c: (1194.0, 1195.0, true), class: Class::Oxide },
    Row { phase: Phase::Pyrope, mohs: (7.0, 7.5), mohs_read: true, k_gpa: 173.814, g_gpa: 94.0, k_basis: "HA04", g_basis: "HA04", cond: 4.184, cond_basis: b'J', cp: [633.5, 0.0, -5196100.0, -4315.2], cp_basis: "HP11", t_break_c: (1705.0, 1705.0, true), class: Class::Mafic },
    Row { phase: Phase::Almandine, mohs: (7.0, 7.5), mohs_read: true, k_gpa: 174.104, g_gpa: 92.1, k_basis: "HA04", g_basis: "HA04", cond: 3.5564, cond_basis: b'R', cp: [677.3, 0.0, -3772700.0, -5044.0], cp_basis: "HP11", t_break_c: (570.0, 570.0, true), class: Class::Mafic },
    Row { phase: Phase::Grossular, mohs: (6.5, 7.0), mohs_read: true, k_gpa: 166.028, g_gpa: 109.0, k_basis: "HA04", g_basis: "HA04", cond: 5.3137, cond_basis: b'R', cp: [626.0, 0.0, -5779200.0, -4002.9], cp_basis: "HP11", t_break_c: (1535.0, 1545.0, true), class: Class::Mafic },
    Row { phase: Phase::Andradite, mohs: (6.5, 7.0), mohs_read: true, k_gpa: 158.8, g_gpa: 85.88, k_basis: "HP11", g_basis: "nu:silicate", cond: 4.184, cond_basis: b'J', cp: [638.6, 0.0, -4955100.0, -3989.2], cp_basis: "HP11", t_break_c: (1535.0, 1545.0, false), class: Class::Mafic },
    Row { phase: Phase::Andalusite, mohs: (6.5, 7.5), mohs_read: true, k_gpa: 144.2, g_gpa: 77.984, k_basis: "HP11", g_basis: "nu:silicate", cond: 6.276, cond_basis: b'J', cp: [277.3, -0.006588, -1914100.0, -2265.6], cp_basis: "HP11", t_break_c: (1325.0, 1410.0, true), class: Class::Mafic },
    Row { phase: Phase::Kyanite, mohs: (5.5, 7.0), mohs_read: true, k_gpa: 156.0, g_gpa: 83.687, k_basis: "HA04", g_basis: "HA04", cond: 9.6232, cond_basis: b'R', cp: [279.4, -0.007124, -2055600.0, -2289.4], cp_basis: "HP11", t_break_c: (1000.0, 1325.0, true), class: Class::Mafic },
    Row { phase: Phase::Sillimanite, mohs: (6.5, 7.5), mohs_read: true, k_gpa: 170.564, g_gpa: 91.5, k_basis: "HA04", g_basis: "HA04", cond: 8.368, cond_basis: b'J', cp: [280.2, -0.0069, -1375700.0, -2399.4], cp_basis: "HP11", t_break_c: (1345.0, 1550.0, true), class: Class::Mafic },
    Row { phase: Phase::Zoisite, mohs: (6.0, 7.0), mohs_read: true, k_gpa: 125.0, g_gpa: 61.2, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [662.0, 0.010416, -6006400.0, -4260.7], cp_basis: "HP11", t_break_c: (635.0, 792.0, true), class: Class::Mafic },
    Row { phase: Phase::Clinozoisite, mohs: (6.5, 6.5), mohs_read: true, k_gpa: 125.0, g_gpa: 61.2, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [630.9, 0.013693, -6645800.0, -3731.1], cp_basis: "HP11", t_break_c: (900.0, 1000.0, true), class: Class::Mafic },
    Row { phase: Phase::Epidote, mohs: (6.0, 7.0), mohs_read: true, k_gpa: 162.0, g_gpa: 61.2, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'R', cp: [613.3, 0.02207, -7160000.0, -2987.7], cp_basis: "HP11", t_break_c: (900.0, 1000.0, true), class: Class::Mafic },
    Row { phase: Phase::FerricEpidote, mohs: (6.0, 7.0), mohs_read: true, k_gpa: 151.3, g_gpa: 81.824, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.5104, cond_basis: b'J', cp: [584.7, 0.030447, -7674200.0, -2244.3], cp_basis: "HP11", t_break_c: (900.0, 1000.0, false), class: Class::Mafic },
    Row { phase: Phase::Lawsonite, mohs: (6.0, 6.0), mohs_read: true, k_gpa: 122.8, g_gpa: 60.123, k_basis: "HA04", g_basis: "HA04", cond: 2.5104, cond_basis: b'J', cp: [687.8, 0.001566, 375900.0, -7179.2], cp_basis: "HP11", t_break_c: (300.0, 600.0, false), class: Class::Mafic },
    Row { phase: Phase::Prehnite, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 83.5, g_gpa: 50.341, k_basis: "HA04", g_basis: "HA04", cond: 2.5104, cond_basis: b'J', cp: [724.9, -0.013865, -2059000.0, -6323.9], cp_basis: "HP11", t_break_c: (250.0, 350.0, false), class: Class::Mafic },
    Row { phase: Phase::FerricPrehnite, mohs: (6.5, 6.5), mohs_read: true, k_gpa: 109.3, g_gpa: 59.11, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.5104, cond_basis: b'J', cp: [737.1, -0.01681, -1957300.0, -6358.1], cp_basis: "HP11", t_break_c: (250.0, 350.0, false), class: Class::Mafic },
    Row { phase: Phase::Pumpellyite, mohs: (5.5, 5.5), mohs_read: true, k_gpa: 161.5, g_gpa: 79.07, k_basis: "HA04", g_basis: "HA04", cond: 2.5104, cond_basis: b'J', cp: [1720.8, -0.024928, -5998700.0, -14620.3], cp_basis: "HP11", t_break_c: (250.0, 350.0, false), class: Class::Mafic },
    Row { phase: Phase::FePumpellyite, mohs: (5.0, 5.0), mohs_read: true, k_gpa: 161.5, g_gpa: 87.34, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.5104, cond_basis: b'J', cp: [1737.2, -0.024582, -5161100.0, -14963.0], cp_basis: "HP11", t_break_c: (250.0, 350.0, false), class: Class::Mafic },
    Row { phase: Phase::Jadeite, mohs: (6.0, 7.0), mohs_read: true, k_gpa: 139.0, g_gpa: 85.0, k_basis: "HA04", g_basis: "HA04", cond: 5.5229, cond_basis: b'R', cp: [319.4, 0.003616, -1173900.0, -2469.5], cp_basis: "HP11", t_break_c: (800.0, 800.0, true), class: Class::Feldspar },
    Row { phase: Phase::Acmite, mohs: (6.0, 6.0), mohs_read: true, k_gpa: 106.0, g_gpa: 57.326, k_basis: "HP11", g_basis: "nu:silicate", cond: 4.1422, cond_basis: b'J', cp: [307.1, 0.016758, -1685500.0, -2125.8], cp_basis: "HP11", t_break_c: (800.0, 800.0, false), class: Class::Mafic },
    Row { phase: Phase::Wollastonite, mohs: (4.5, 5.0), mohs_read: true, k_gpa: 79.5, g_gpa: 42.994, k_basis: "HP11", g_basis: "nu:silicate", cond: 4.184, cond_basis: b'J', cp: [159.3, 0.0, -967300.0, -1075.4], cp_basis: "HP11", t_break_c: (1540.0, 1540.0, true), class: Class::Mafic },
    Row { phase: Phase::CaTschermak, mohs: (6.0, 6.5), mohs_read: false, k_gpa: 112.241, g_gpa: 75.161, k_basis: "SLB11", g_basis: "SLB11", cond: 4.184, cond_basis: b'J', cp: [347.6, -0.006974, -1781600.0, -2757.5], cp_basis: "HP11", t_break_c: (1550.0, 1557.0, false), class: Class::Mafic },
    Row { phase: Phase::Glaucophane, mohs: (6.0, 6.0), mohs_read: true, k_gpa: 96.0, g_gpa: 55.675, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [1717.5, -0.12107, 7075000.0, -19272.0], cp_basis: "HP11", t_break_c: (600.0, 800.0, true), class: Class::Mafic },
    Row { phase: Phase::FerroGlaucophane, mohs: (6.0, 6.0), mohs_read: true, k_gpa: 89.0, g_gpa: 51.616, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [1762.9, -0.118992, 9423700.0, -20207.1], cp_basis: "HP11", t_break_c: (600.0, 800.0, false), class: Class::Mafic },
    Row { phase: Phase::Pargasite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 91.2, g_gpa: 52.892, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [1280.2, 0.022997, -12359500.0, -8065.8], cp_basis: "HP11", t_break_c: (750.0, 1000.0, false), class: Class::Mafic },
    Row { phase: Phase::Tschermakite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 76.0, g_gpa: 44.076, k_basis: "HA04", g_basis: "HA04", cond: 2.7196, cond_basis: b'J', cp: [1244.8, 0.024348, -11965000.0, -8112.1], cp_basis: "HP11", t_break_c: (750.0, 1000.0, false), class: Class::Mafic },
    Row { phase: Phase::FerroActinolite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 76.0, g_gpa: 44.076, k_basis: "HA04", g_basis: "HA04", cond: 3.3472, cond_basis: b'J', cp: [1290.0, 0.029992, -8447500.0, -8947.0], cp_basis: "HP11", t_break_c: (650.0, 650.0, false), class: Class::Mafic },
    Row { phase: Phase::Riebeckite, mohs: (6.0, 6.0), mohs_read: true, k_gpa: 89.0, g_gpa: 48.132, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7196, cond_basis: b'J', cp: [1787.3, -0.124882, 9627100.0, -20275.5], cp_basis: "HP11", t_break_c: (650.0, 650.0, false), class: Class::Mafic },
    Row { phase: Phase::Anthophyllite, mohs: (5.5, 6.0), mohs_read: true, k_gpa: 70.0, g_gpa: 40.597, k_basis: "HA04", g_basis: "HA04", cond: 4.184, cond_basis: b'J', cp: [1277.3, 0.025825, -9704600.0, -9074.7], cp_basis: "HP11", t_break_c: (670.0, 729.0, true), class: Class::Mafic },
    Row { phase: Phase::Grunerite, mohs: (5.0, 6.0), mohs_read: true, k_gpa: 64.8, g_gpa: 35.044, k_basis: "HP11", g_basis: "nu:silicate", cond: 3.3472, cond_basis: b'J', cp: [1383.1, 0.030669, -4224700.0, -11257.6], cp_basis: "HP11", t_break_c: (650.0, 650.0, true), class: Class::Mafic },
    Row { phase: Phase::Paragonite, mohs: (2.5, 3.0), mohs_read: true, k_gpa: 51.5, g_gpa: 27.852, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'J', cp: [803.0, -0.03158, 217000.0, -8151.0], cp_basis: "HP11", t_break_c: (650.0, 920.0, false), class: Class::Sheet },
    Row { phase: Phase::Margarite, mohs: (3.5, 4.5), mohs_read: true, k_gpa: 100.0, g_gpa: 54.081, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'J', cp: [744.4, -0.0168, -2074400.0, -6783.2], cp_basis: "HP11", t_break_c: (650.0, 920.0, false), class: Class::Sheet },
    Row { phase: Phase::Eastonite, mohs: (2.0, 3.0), mohs_read: false, k_gpa: 53.0, g_gpa: 28.663, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'J', cp: [785.5, -0.038031, -2130300.0, -6893.7], cp_basis: "HP11", t_break_c: (500.0, 1012.0, false), class: Class::Sheet },
    Row { phase: Phase::Celadonite, mohs: (2.0, 2.0), mohs_read: true, k_gpa: 60.0, g_gpa: 36.173, k_basis: "HA04", g_basis: "HA04", cond: 2.7614, cond_basis: b'J', cp: [741.2, -0.018748, -2368800.0, -6616.9], cp_basis: "HP11", t_break_c: (650.0, 920.0, false), class: Class::Sheet },
    Row { phase: Phase::FerroCeladonite, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 70.0, g_gpa: 37.856, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.5104, cond_basis: b'J', cp: [756.3, -0.019147, -1586100.0, -6928.7], cp_basis: "HP11", t_break_c: (650.0, 920.0, false), class: Class::Sheet },
    Row { phase: Phase::Clinochlore, mohs: (2.0, 2.5), mohs_read: true, k_gpa: 77.9, g_gpa: 46.965, k_basis: "HA04", g_basis: "HA04", cond: 5.4392, cond_basis: b'D', cp: [1170.8, -0.001508, -3825800.0, -10315.0], cp_basis: "HP11", t_break_c: (500.0, 500.0, true), class: Class::Sheet },
    Row { phase: Phase::Daphnite, mohs: (2.0, 3.0), mohs_read: true, k_gpa: 77.9, g_gpa: 46.965, k_basis: "HA04", g_basis: "HA04", cond: 4.6024, cond_basis: b'J', cp: [1192.0, -0.00594, -4826400.0, -9768.3], cp_basis: "HP11", t_break_c: (500.0, 500.0, false), class: Class::Sheet },
    Row { phase: Phase::Amesite, mohs: (2.5, 3.0), mohs_read: true, k_gpa: 87.0, g_gpa: 47.05, k_basis: "HP11", g_basis: "nu:silicate", cond: 5.4392, cond_basis: b'J', cp: [1186.0, -0.002599, -3627200.0, -10677.0], cp_basis: "HP11", t_break_c: (500.0, 500.0, false), class: Class::Sheet },
    Row { phase: Phase::Sudoite, mohs: (2.5, 3.5), mohs_read: true, k_gpa: 87.0, g_gpa: 47.05, k_basis: "HP11", g_basis: "nu:silicate", cond: 5.4392, cond_basis: b'J', cp: [1436.1, -0.048749, -2748500.0, -13764.0], cp_basis: "HP11", t_break_c: (500.0, 500.0, false), class: Class::Sheet },
    Row { phase: Phase::Talc, mohs: (1.0, 1.0), mohs_read: true, k_gpa: 41.6, g_gpa: 22.6, k_basis: "HA04", g_basis: "HA04", cond: 5.4392, cond_basis: b'D', cp: [622.2, 0.0, -6385500.0, -3916.3], cp_basis: "HP11", t_break_c: (675.0, 840.0, true), class: Class::Sheet },
    Row { phase: Phase::FeTalc, mohs: (1.5, 2.0), mohs_read: true, k_gpa: 43.0, g_gpa: 23.255, k_basis: "HP11", g_basis: "nu:silicate", cond: 4.6024, cond_basis: b'J', cp: [579.7, 0.039494, -6459300.0, -3088.1], cp_basis: "HP11", t_break_c: (675.0, 840.0, false), class: Class::Sheet },
    Row { phase: Phase::Pyrophyllite, mohs: (1.0, 2.0), mohs_read: true, k_gpa: 37.0, g_gpa: 20.01, k_basis: "HP11", g_basis: "nu:silicate", cond: 5.4392, cond_basis: b'J', cp: [784.5, -0.042948, 1251000.0, -8495.9], cp_basis: "HP11", t_break_c: (675.0, 840.0, false), class: Class::Sheet },
    Row { phase: Phase::Chrysotile, mohs: (2.5, 2.5), mohs_read: true, k_gpa: 62.8, g_gpa: 33.963, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'D', cp: [624.7, -0.02077, -1721800.0, -5619.4], cp_basis: "HP11", t_break_c: (550.0, 850.0, true), class: Class::Sheet },
    Row { phase: Phase::Lizardite, mohs: (2.5, 2.5), mohs_read: true, k_gpa: 71.0, g_gpa: 38.397, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'D', cp: [614.7, -0.02077, -1721800.0, -5619.4], cp_basis: "HP11", t_break_c: (450.0, 775.0, true), class: Class::Sheet },
    Row { phase: Phase::Antigorite, mohs: (2.5, 3.5), mohs_read: true, k_gpa: 63.5, g_gpa: 18.077, k_basis: "HA04", g_basis: "HA04", cond: 2.7614, cond_basis: b'D', cp: [9621.0, -0.091183, -35941600.0, -83034.2], cp_basis: "HP11", t_break_c: (514.0, 800.0, true), class: Class::Sheet },
    Row { phase: Phase::Brucite, mohs: (2.5, 2.5), mohs_read: true, k_gpa: 39.6, g_gpa: 23.874, k_basis: "HA04", g_basis: "HA04", cond: 5.3974, cond_basis: b'R', cp: [158.4, -0.004076, -1052300.0, -1171.3], cp_basis: "HP11", t_break_c: (350.0, 450.0, true), class: Class::Sheet },
    Row { phase: Phase::AlbiteHigh, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 57.76, g_gpa: 29.782, k_basis: "HA04", g_basis: "HA04", cond: 2.343, cond_basis: b'J', cp: [452.0, -0.013364, -1275900.0, -3953.6], cp_basis: "HP11", t_break_c: (1100.0, 1120.0, true), class: Class::Feldspar },
    Row { phase: Phase::Coesite, mohs: (7.5, 8.0), mohs_read: true, k_gpa: 97.4, g_gpa: 61.6, k_basis: "HA04", g_basis: "HA04", cond: 7.5312, cond_basis: b'J', cp: [107.8, -0.003279, -190300.0, -1041.6], cp_basis: "HP11", t_break_c: (1723.0, 1723.0, false), class: Class::Quartz },
    Row { phase: Phase::Laumontite, mohs: (3.0, 4.0), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "HA04", g_basis: "HA04", cond: 1.3807, cond_basis: b'J', cp: [1013.4, -0.021413, -2235800.0, -8806.7], cp_basis: "HP11", t_break_c: (227.0, 227.0, false), class: Class::Feldspar },
    Row { phase: Phase::Heulandite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 27.4, g_gpa: 14.818, k_basis: "HP11", g_basis: "nu:silicate", cond: 1.3807, cond_basis: b'J', cp: [1504.8, -0.033224, -2959300.0, -13297.2], cp_basis: "HP11", t_break_c: (227.0, 227.0, false), class: Class::Feldspar },
    Row { phase: Phase::Stilbite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 86.0, g_gpa: 46.509, k_basis: "HP11", g_basis: "nu:silicate", cond: 1.3807, cond_basis: b'J', cp: [1588.4, -0.032043, -3071600.0, -13966.9], cp_basis: "HP11", t_break_c: (227.0, 227.0, false), class: Class::Feldspar },
    Row { phase: Phase::Wairakite, mohs: (5.5, 6.0), mohs_read: true, k_gpa: 46.6, g_gpa: 28.0, k_basis: "HA04", g_basis: "HA04", cond: 1.3807, cond_basis: b'J', cp: [838.3, -0.02146, -2272000.0, -7292.3], cp_basis: "HP11", t_break_c: (227.0, 227.0, false), class: Class::Feldspar },
    Row { phase: Phase::Analcite, mohs: (5.0, 5.5), mohs_read: true, k_gpa: 40.0, g_gpa: 21.632, k_basis: "HP11", g_basis: "nu:silicate", cond: 1.3807, cond_basis: b'J', cp: [643.5, -0.016067, 9302300.0, -9179.6], cp_basis: "HP11", t_break_c: (227.0, 227.0, true), class: Class::Feldspar },
    Row { phase: Phase::Rutile, mohs: (6.0, 6.5), mohs_read: true, k_gpa: 222.0, g_gpa: 114.817, k_basis: "HP11", g_basis: "nu:oxide", cond: 4.8953, cond_basis: b'R', cp: [90.4, 0.0029, 0.0, -623.8], cp_basis: "HP11", t_break_c: (1825.0, 1830.0, true), class: Class::Oxide },
    Row { phase: Phase::Titanite, mohs: (5.0, 5.5), mohs_read: true, k_gpa: 101.7, g_gpa: 55.0, k_basis: "HP11", g_basis: "nu:silicate", cond: 2.9288, cond_basis: b'J', cp: [227.9, 0.002924, -3539500.0, -894.3], cp_basis: "HP11", t_break_c: (1382.0, 1397.0, true), class: Class::Mafic },
    Row { phase: Phase::Corundum, mohs: (9.0, 9.0), mohs_read: true, k_gpa: 252.546, g_gpa: 163.2, k_basis: "SLB11", g_basis: "SLB11", cond: 23.012, cond_basis: b'R', cp: [139.5, 0.00589, -2460600.0, -589.2], cp_basis: "HP11", t_break_c: (2040.0, 2072.0, true), class: Class::Oxide },
    Row { phase: Phase::Periclase, mohs: (5.5, 5.5), mohs_read: true, k_gpa: 161.384, g_gpa: 130.9, k_basis: "SLB11", g_basis: "SLB11", cond: 16.736, cond_basis: b'J', cp: [60.5, 0.000362, -535800.0, -299.2], cp_basis: "HP11", t_break_c: (2800.0, 2852.0, true), class: Class::Oxide },
    Row { phase: Phase::Spinel, mohs: (7.5, 8.0), mohs_read: true, k_gpa: 196.2, g_gpa: 107.81, k_basis: "HA04", g_basis: "HA04", cond: 13.8072, cond_basis: b'R', cp: [222.9, 0.006127, -1686000.0, -1551.0], cp_basis: "HP11", t_break_c: (2135.0, 2135.0, true), class: Class::Oxide },
    Row { phase: Phase::Hercynite, mohs: (7.5, 8.0), mohs_read: true, k_gpa: 209.07, g_gpa: 84.5, k_basis: "HA04", g_basis: "HA04", cond: 6.276, cond_basis: b'J', cp: [216.7, 0.005868, -2430200.0, -1178.3], cp_basis: "HP11", t_break_c: (1440.0, 1440.0, true), class: Class::Oxide },
    Row { phase: Phase::Diaspore, mohs: (6.5, 7.0), mohs_read: true, k_gpa: 228.0, g_gpa: 117.92, k_basis: "HP11", g_basis: "nu:oxide", cond: 4.184, cond_basis: b'J', cp: [145.1, 0.008709, 584400.0, -1741.1], cp_basis: "HP11", t_break_c: (238.0, 500.0, false), class: Class::Earthy },
    Row { phase: Phase::Magnesite, mohs: (3.5, 4.5), mohs_read: true, k_gpa: 102.8, g_gpa: 44.781, k_basis: "HP11", g_basis: "nu:carbonate", cond: 8.2843, cond_basis: b'R', cp: [186.4, -0.003772, 0.0, -1886.2], cp_basis: "HP11", t_break_c: (350.0, 900.0, true), class: Class::Dolomite },
    Row { phase: Phase::Siderite, mohs: (3.75, 4.25), mohs_read: true, k_gpa: 120.0, g_gpa: 52.273, k_basis: "HP11", g_basis: "nu:carbonate", cond: 2.9706, cond_basis: b'R', cp: [168.4, 0.0, 0.0, -1483.6], cp_basis: "HP11", t_break_c: (450.0, 600.0, true), class: Class::Dolomite },
    Row { phase: Phase::Ankerite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 91.4, g_gpa: 39.815, k_basis: "HP11", g_basis: "nu:carbonate", cond: 4.184, cond_basis: b'J', cp: [341.0, -0.001161, 0.0, -3054.8], cp_basis: "HP11", t_break_c: (610.0, 900.0, true), class: Class::Dolomite },
    Row { phase: Phase::Nepheline, mohs: (5.5, 6.0), mohs_read: true, k_gpa: 53.078, g_gpa: 30.7, k_basis: "SLB11", g_basis: "SLB11", cond: 1.3807, cond_basis: b'R', cp: [272.7, -0.012398, 0.0, -2763.1], cp_basis: "HP11", t_break_c: (1526.0, 1526.0, true), class: Class::Feldspar },
    Row { phase: Phase::Leucite, mohs: (5.5, 6.0), mohs_read: true, k_gpa: 45.0, g_gpa: 24.336, k_basis: "HP11", g_basis: "nu:silicate", cond: 1.3807, cond_basis: b'J', cp: [369.8, -0.016332, 684700.0, -3683.1], cp_basis: "HP11", t_break_c: (1686.0, 1686.0, true), class: Class::Feldspar },
    Row { phase: Phase::Greenalite, mohs: (2.5, 2.5), mohs_read: true, k_gpa: 71.0, g_gpa: 38.397, k_basis: "proxy:Lizardite", g_basis: "nu:silicate", cond: 2.7614, cond_basis: b'J', cp: [824.5925833970872, -0.02786202693534651, -2309717.7649147627, -7538.174008689753], cp_basis: "proxy:Lizardite", t_break_c: (f64::NAN, f64::NAN, false), class: Class::Sheet },
    Row { phase: Phase::Rhodochrosite, mohs: (3.5, 4.0), mohs_read: true, k_gpa: 95.3, g_gpa: 41.514, k_basis: "HP11", g_basis: "nu:carbonate", cond: 3.8702, cond_basis: b'R', cp: [169.5, 0.0, 0.0, -1534.3], cp_basis: "HP11", t_break_c: (f64::NAN, f64::NAN, false), class: Class::Dolomite },
];

/// What each phase does at its breakdown temperature (same order).
pub const KIND: [Break; 109] = [
    Break::Melts,       // Forsterite
    Break::Incongruent, // Fayalite
    Break::Incongruent, // Enstatite
    Break::Decomposes,  // Ferrosilite
    Break::Melts,       // Diopside
    Break::Decomposes,  // Hedenbergite
    Break::Melts,       // Albite
    Break::Melts,       // Anorthite
    Break::Incongruent, // KFeldspar
    Break::Melts,       // Quartz
    Break::Melts,       // Opal
    Break::Dehydrates,  // Muscovite
    Break::Dehydrates,  // Phlogopite
    Break::Decomposes,  // Annite
    Break::Decomposes,  // Tremolite
    Break::Melts,       // Magnetite
    Break::Melts,       // Ilmenite
    Break::Decomposes,  // Hematite
    Break::Dehydrates,  // Goethite
    Break::Dehydrates,  // Gibbsite
    Break::Dehydrates,  // Kaolinite
    Break::Dehydrates,  // Smectite
    Break::Dehydrates,  // Illite
    Break::Decomposes,  // Calcite
    Break::Unknown,     // Aragonite
    Break::Decomposes,  // Dolomite
    Break::Dehydrates,  // Gypsum
    Break::Melts,       // Anhydrite
    Break::Melts,       // Halite
    Break::Melts,       // Sylvite
    Break::Decomposes,  // Pyrite
    Break::Incongruent, // Apatite
    Break::Decomposes,  // Organic
    Break::Dehydrates,  // MontmorCa
    Break::Dehydrates,  // Analcime
    Break::Melts,       // Glauberite
    Break::Dehydrates,  // Polyhalite
    Break::Dehydrates,  // Epsomite
    Break::Dehydrates,  // Hexahydrite
    Break::Dehydrates,  // Kieserite
    Break::Dehydrates,  // Carnallite
    Break::Dehydrates,  // Bischofite
    Break::Dehydrates,  // Kainite
    Break::Melts,       // Pyrrhotite
    Break::Incongruent, // Pyrope
    Break::Decomposes,  // Almandine
    Break::Incongruent, // Grossular
    Break::Incongruent, // Andradite
    Break::Decomposes,  // Andalusite
    Break::Decomposes,  // Kyanite
    Break::Decomposes,  // Sillimanite
    Break::Dehydrates,  // Zoisite
    Break::Decomposes,  // Clinozoisite
    Break::Decomposes,  // Epidote
    Break::Decomposes,  // FerricEpidote
    Break::Dehydrates,  // Lawsonite
    Break::Dehydrates,  // Prehnite
    Break::Dehydrates,  // FerricPrehnite
    Break::Dehydrates,  // Pumpellyite
    Break::Dehydrates,  // FePumpellyite
    Break::Decomposes,  // Jadeite
    Break::Decomposes,  // Acmite
    Break::Melts,       // Wollastonite
    Break::Melts,       // CaTschermak
    Break::Decomposes,  // Glaucophane
    Break::Decomposes,  // FerroGlaucophane
    Break::Decomposes,  // Pargasite
    Break::Decomposes,  // Tschermakite
    Break::Dehydrates,  // FerroActinolite
    Break::Dehydrates,  // Riebeckite
    Break::Dehydrates,  // Anthophyllite
    Break::Dehydrates,  // Grunerite
    Break::Dehydrates,  // Paragonite
    Break::Dehydrates,  // Margarite
    Break::Dehydrates,  // Eastonite
    Break::Dehydrates,  // Celadonite
    Break::Dehydrates,  // FerroCeladonite
    Break::Dehydrates,  // Clinochlore
    Break::Dehydrates,  // Daphnite
    Break::Dehydrates,  // Amesite
    Break::Dehydrates,  // Sudoite
    Break::Dehydrates,  // Talc
    Break::Dehydrates,  // FeTalc
    Break::Dehydrates,  // Pyrophyllite
    Break::Dehydrates,  // Chrysotile
    Break::Dehydrates,  // Lizardite
    Break::Dehydrates,  // Antigorite
    Break::Dehydrates,  // Brucite
    Break::Melts,       // AlbiteHigh
    Break::Melts,       // Coesite
    Break::Dehydrates,  // Laumontite
    Break::Dehydrates,  // Heulandite
    Break::Dehydrates,  // Stilbite
    Break::Dehydrates,  // Wairakite
    Break::Dehydrates,  // Analcite
    Break::Melts,       // Rutile
    Break::Melts,       // Titanite
    Break::Melts,       // Corundum
    Break::Melts,       // Periclase
    Break::Melts,       // Spinel
    Break::Incongruent, // Hercynite
    Break::Dehydrates,  // Diaspore
    Break::Decomposes,  // Magnesite
    Break::Decomposes,  // Siderite
    Break::Decomposes,  // Ankerite
    Break::Melts,       // Nepheline
    Break::Melts,       // Leucite
    Break::Unknown,     // Greenalite
    Break::Unknown,     // Rhodochrosite
];
