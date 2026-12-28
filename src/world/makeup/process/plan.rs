//! The planner: given a target product, an amount and the stock a player holds, the cheapest chain of recipes.
//!
//! The recipes are a hypergraph (a recipe takes several things and makes several, so a by-product of one is the feed of
//! another and a loop, water to hydrogen to water, is ordinary). The planner first prunes it by graph search (a recipe is a
//! candidate only if it lies on a path back from the target, and every one of its inputs can be had from the raw minerals,
//! the air, the water or something another candidate makes), then solves the chain as a linear programme over the
//! candidates' extents (`lp`):
//!
//! ```text
//!   minimise   w_e * electricity + w_t * external heat + M * shortage
//!   subject to for every thing: (what recipes make - what they take) + drawn from stock + shortage - surplus = demand
//!              drawn from stock <= stock,   water and the air's gases are drawn freely,
//!              heat: heat the recipes need <= external heat + `heat_recovery` * heat the recipes give out
//! ```
//!
//! so by-products are used where a recipe wants them, nothing is made twice, and the answer is the least-energy route under
//! the model (not a heuristic: another route is never cheaper). The plan lists the steps in an order a works could run them,
//! each with its works and hours, the raw minerals, the energy, and what is left over.
//!
//! Judgments: the weights (an electric kJ and a heat kJ cost the same by default: both are the sun's, the wind's or the
//! ground's), and the heat reuse (a share of an exothermic step's heat serves an endothermic one). The reuse is OFF by
//! default: a solver that is paid for exothermic heat farms it (it burns a by-product hydrogen with a by-product chlorine, or
//! methanates a spare carbon dioxide, for the credit), and temperatures and distances rarely match in a real works; a game
//! that wants it sets `heat_recovery` (0.2-0.3 is the order of a good plant).

use super::lp::{self, LpError};
use super::works::Energy;
use super::sea::Sea;
use super::{recipes_in, Product, Recipe, Thing};
use crate::world::makeup::Makeup;
use crate::world::matter::El;

/// How a plan is costed.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Cost of a kJ of electricity.
    pub electric_weight: f64,
    /// Cost of a kJ of heat handed to a works.
    pub thermal_weight: f64,
    /// The share of the heat the exothermic recipes give out that can serve the endothermic ones, 0..1.
    pub heat_recovery: f64,
    /// The stock is not a limit: any raw mineral may be drawn, and the plan says how much it takes.
    pub unlimited_raw: bool,
    /// The works stand on a coast: the sea is free to draw (a tonne of Millero's holds 28 mol of sulphate, 51 of magnesium).
    pub coast: bool,
    /// What `Product::Seawater` is in this world: Millero's Reference Composition unless the world's own sea is told
    /// (`Settings::in_world`).
    pub sea: Sea,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { electric_weight: 1.0, thermal_weight: 1.0, heat_recovery: 0.0, unlimited_raw: false, coast: true, sea: Sea::MILLERO }
    }
}

impl Settings {
    /// The default settings for the world a makeup is of: its realm's own sea (`Sea::of_makeup`), Millero's where the chemistry
    /// kept none.
    pub fn in_world(mk: &Makeup) -> Settings {
        Settings { sea: Sea::of_makeup(mk), ..Settings::default() }
    }
}

/// One recipe in a plan.
#[derive(Clone, Debug)]
pub struct Step {
    /// Its index in `recipes()`.
    pub recipe: usize,
    pub name: &'static str,
    pub works: &'static str,
    /// Moles of reaction as written.
    pub extent: f64,
    /// Hours of one works of its type.
    pub hours: f64,
    /// Its energy, kJ in all.
    pub energy: Energy,
}

#[derive(Clone, Debug)]
pub struct Plan {
    pub target: Thing,
    pub amount_kg: f64,
    pub steps: Vec<Step>,
    /// The sea its sea water and brine are (`Settings::sea`): a unit of `Product::Seawater` in `raw`, `free` and `by_products` is
    /// this sea's, and `Plan::execute` runs it on this sea's recipes.
    pub sea: Sea,
    /// Kilograms of each raw thing the plan takes from the stock (or, with `unlimited_raw`, needs).
    pub raw: Vec<(Thing, f64)>,
    /// Kilograms of water and of the air's gases it takes.
    pub free: Vec<(Thing, f64)>,
    /// Kilograms of raw things the stock lacks.
    pub shortfall: Vec<(Thing, f64)>,
    /// Kilograms of each thing made beyond the target.
    pub by_products: Vec<(Thing, f64)>,
    /// Kilograms of what the plan's loops must be lent to begin (the steam and hydrogen a loop circulates), when it is run
    /// in `BATCHES` rounds: a continuous works holds about this much working inventory, the plan is the steady state.
    pub priming: Vec<(Thing, f64)>,
    /// Gross: all the heat the steps need, the electricity they take, the heat they give out, kJ.
    pub energy: Energy,
    /// The heat that must come from outside after the exothermic steps' share is reused, kJ.
    pub external_heat_kj: f64,
    /// Electricity plus external heat, kJ.
    pub total_kj: f64,
    /// Hours of each works type (one works running at its rate).
    pub works_hours: Vec<(&'static str, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum PlanError {
    /// The target cannot be made from anything: no recipe chain leads to it.
    NoRoute(String),
    /// The target has no formula.
    UnknownTarget,
    Lp(LpError),
}

impl Plan {
    /// Total energy a tonne of the target costs, GJ.
    pub fn gj_per_tonne(&self) -> f64 {
        self.total_kj / 1.0e6 / (self.amount_kg / 1000.0)
    }

    /// Whether the stock covers the plan.
    pub fn covered(&self) -> bool {
        self.shortfall.is_empty()
    }

    /// Run the plan on `stock` (kilograms) through `Recipe::run`: in `BATCHES` rounds, each step a round's share of its
    /// extent, in the plan's order, so a loop (steam to hydrogen to steam) circulates a little at a time. What a step
    /// lacks that no step has yet made is borrowed, and the air and the water are drawn as the steps ask: both are
    /// returned, with the stock after (moles). An `Err` is a step the stock could not feed at all.
    pub fn execute(&self, stock: &[(Thing, f64)]) -> Result<Executed, String> {
        let mut mol: Vec<(Thing, f64)> = Vec::new();
        for &(t, kg) in stock.iter().chain(self.shortfall.iter()) {
            let t = t.canon();
            let m = kg * 1000.0 / t.molar_mass_in(&self.sea).ok_or("a stock thing with no formula")?;
            match mol.iter_mut().find(|x| x.0 == t) {
                Some(x) => x.1 += m,
                None => mol.push((t, m)),
            }
        }
        let (priming, free) = run_batches(&recipes_in(&self.sea), &self.steps, &mut mol, BATCHES, true)?;
        Ok(Executed { end: mol, priming, free })
    }
}

/// The rounds a plan is run in (a loop's working inventory is about a round's share).
pub const BATCHES: usize = 200;

/// A plan run on a stock: the stock after, the loops' start-up charge and the air and water drawn, all in moles.
#[derive(Clone, Debug)]
pub struct Executed {
    pub end: Vec<(Thing, f64)>,
    pub priming: Vec<(Thing, f64)>,
    pub free: Vec<(Thing, f64)>,
}

fn add_to(v: &mut Vec<(Thing, f64)>, t: Thing, m: f64) {
    match v.iter_mut().find(|x| x.0 == t) {
        Some(x) => x.1 += m,
        None => v.push((t, m)),
    }
}

/// Run `steps` on `hand` in `batches` rounds. A lack is borrowed (the start-up charge) unless it is the air or the water
/// (drawn freely), or rounding (a part in a million, made up silently). Returns (the charge, the free draws).
fn run_batches(all: &[Recipe], steps: &[Step], hand: &mut Vec<(Thing, f64)>, batches: usize, strict: bool) -> Result<(Vec<(Thing, f64)>, Vec<(Thing, f64)>), String> {
    let (mut priming, mut free): (Vec<(Thing, f64)>, Vec<(Thing, f64)>) = (Vec::new(), Vec::new());
    for _ in 0..batches {
        for s in steps {
            let r = &all[s.recipe];
            let ext = s.extent / batches as f64;
            for &(t, n) in &r.inputs {
                let t = t.canon();
                let need = n as f64 * ext;
                let have = hand.iter().find(|x| x.0 == t).map_or(0.0, |x| x.1);
                if have < need {
                    let lack = need - have;
                    if t.is_free() {
                        add_to(&mut free, t, lack);
                    } else if strict && !is_made_by(all, steps, t) && lack > 1e-6 * need + 1e-9 {
                        return Err(format!("{}: needs {:.3} mol of {}, has {:.3}, and no step makes it", r.name, need, t.name(), have));
                    } else if lack > 1e-6 * need + 1e-9 {
                        add_to(&mut priming, t, lack);
                    }
                    add_to(hand, t, lack + 1e-12);
                }
            }
            r.run(hand, ext)?;
        }
    }
    Ok((priming, free))
}

fn is_made_by(all: &[Recipe], steps: &[Step], t: Thing) -> bool {
    steps.iter().any(|s| all[s.recipe].outputs.iter().any(|&(o, _)| o.canon() == t))
}

/// Plan `amount_kg` of `target` from `stock` (kilograms of each thing held).
pub fn plan(target: Thing, amount_kg: f64, stock: &[(Thing, f64)], set: &Settings) -> Result<Plan, PlanError> {
    let sea = &set.sea;
    let all = recipes_in(sea);
    let target = target.canon();
    let t_kg_mol = target.molar_mass_in(sea).ok_or(PlanError::UnknownTarget)? / 1000.0;
    let target_mol = amount_kg / t_kg_mol;

    // ---- the graph: things, raw things, candidate recipes
    let mut things: Vec<Thing> = Vec::new();
    let id = |t: Thing, things: &mut Vec<Thing>| -> usize {
        let t = t.canon();
        match things.iter().position(|&x| x == t) {
            Some(i) => i,
            None => {
                things.push(t);
                things.len() - 1
            }
        }
    };
    for r in &all {
        for &(t, _) in r.inputs.iter().chain(r.outputs.iter()) {
            id(t, &mut things);
        }
    }
    id(target, &mut things);
    let nt = things.len();
    let tix = id(target, &mut things);
    let made_by: Vec<Vec<usize>> = (0..nt).map(|t| (0..all.len()).filter(|&r| all[r].outputs.iter().any(|&(o, _)| o.canon() == things[t])).collect()).collect();
    // the sea is free only at a coast
    let is_free = |t: usize| things[t].is_free() && (set.coast || things[t].canon() != Thing::Product(Product::Seawater));
    let is_raw = |t: usize| made_by[t].is_empty() && !is_free(t);
    // forward closure: what can be had (raw minerals and the air are always at hand structurally)
    let mut have = vec![false; nt];
    for t in 0..nt {
        if is_raw(t) || is_free(t) {
            have[t] = true;
        }
    }
    loop {
        let mut grew = false;
        for r in &all {
            if r.inputs.iter().all(|&(t, _)| have[id_of(&things, t)]) {
                for &(o, _) in &r.outputs {
                    let i = id_of(&things, o);
                    if !have[i] {
                        have[i] = true;
                        grew = true;
                    }
                }
            }
        }
        if !grew {
            break;
        }
    }
    if !have[tix] {
        return Err(PlanError::NoRoute(format!("nothing makes {}", target.name())));
    }
    // backward closure from the target
    let mut need = vec![false; nt];
    need[tix] = true;
    let mut cand = vec![false; all.len()];
    loop {
        let mut grew = false;
        for (ri, r) in all.iter().enumerate() {
            if cand[ri] || !r.inputs.iter().all(|&(t, _)| have[id_of(&things, t)]) {
                continue;
            }
            if r.outputs.iter().any(|&(o, _)| need[id_of(&things, o)]) {
                cand[ri] = true;
                grew = true;
                for &(i, _) in &r.inputs {
                    need[id_of(&things, i)] = true;
                }
            }
        }
        if !grew {
            break;
        }
    }
    let cands: Vec<usize> = (0..all.len()).filter(|&r| cand[r]).collect();

    // ---- the programme
    // variables: x_r for the candidates; per used thing: stock draw (bounded), shortage / unlimited draw, free draw, surplus
    let used: Vec<usize> = (0..nt).filter(|&t| need[t]).collect();
    let row_of = |t: usize| used.iter().position(|&u| u == t);
    let stock_mol = |t: usize| -> f64 {
        stock.iter().filter(|s| s.0.canon() == things[t]).map(|s| s.1 * 1000.0 / things[t].molar_mass_in(sea).unwrap_or(f64::INFINITY)).sum::<f64>() / target_mol
    };
    // column kinds
    #[derive(Clone, Copy)]
    enum Col {
        X(usize),
        Stock(usize),
        Short(usize),
        Free(usize),
        Surplus(usize),
        Heat,
        HeatSlack,
        Slack(usize),
    }
    let mut cols: Vec<Col> = Vec::new();
    for &r in &cands {
        cols.push(Col::X(r));
    }
    let mut bounds: Vec<(usize, f64)> = Vec::new(); // (stock column, bound)
    for &t in &used {
        let sm = stock_mol(t);
        if sm > 0.0 && !is_free(t) {
            bounds.push((cols.len(), sm));
            cols.push(Col::Stock(t));
        }
        if is_free(t) {
            cols.push(Col::Free(t));
        } else if is_raw(t) && !(things[t].canon() == Thing::Product(Product::Seawater)) {
            // (inland there is no sea to be short of: nothing that needs it can run)
            cols.push(Col::Short(t));
        }
        cols.push(Col::Surplus(t));
    }
    cols.push(Col::Heat);
    cols.push(Col::HeatSlack);
    for i in 0..bounds.len() {
        cols.push(Col::Slack(i));
    }
    let nc = cols.len();
    let nrows = used.len() + 1 + bounds.len();
    let mut a = vec![vec![0.0f64; nc]; nrows];
    let mut b = vec![0.0f64; nrows];
    let mut c = vec![0.0f64; nc];
    let energies: Vec<Energy> = all.iter().map(|r| r.energy()).collect();
    let big_m = 1.0e5;
    for (j, col) in cols.iter().enumerate() {
        match *col {
            Col::X(r) => {
                for &(t, n) in &all[r].inputs {
                    if let Some(i) = row_of(id_of(&things, t)) {
                        a[i][j] -= n as f64;
                    }
                }
                for &(t, n) in &all[r].outputs {
                    if let Some(i) = row_of(id_of(&things, t)) {
                        a[i][j] += n as f64;
                    }
                }
                let e = &energies[r];
                a[used.len()][j] = e.thermal_kj - set.heat_recovery * e.heat_out_kj;
                c[j] = set.electric_weight * e.electric_kj + 1.0e-3;
            }
            Col::Stock(t) => {
                a[row_of(t).unwrap()][j] = 1.0;
                // a tie-breaker: take no more of the stock than the plan uses
                c[j] = 1.0e-5;
            }
            Col::Short(t) => {
                a[row_of(t).unwrap()][j] = 1.0;
                c[j] = if set.unlimited_raw { 1.0e-3 } else { big_m };
            }
            Col::Free(t) => {
                a[row_of(t).unwrap()][j] = 1.0;
                c[j] = 1.0e-7;
            }
            Col::Surplus(t) => a[row_of(t).unwrap()][j] = -1.0,
            Col::Heat => {
                a[used.len()][j] = -1.0;
                c[j] = set.thermal_weight;
            }
            Col::HeatSlack => a[used.len()][j] = 1.0,
            Col::Slack(i) => a[used.len() + 1 + i][j] = 1.0,
        }
    }
    for (i, &(sc, bound)) in bounds.iter().enumerate() {
        a[used.len() + 1 + i][sc] = 1.0;
        b[used.len() + 1 + i] = bound;
    }
    b[row_of(tix).unwrap()] = 1.0;
    let sol = lp::solve(&a, &b, &c).map_err(PlanError::Lp)?;

    // ---- read it back, scaled to the amount
    let x = |j: usize| sol.x[j] * target_mol;
    let mut steps: Vec<Step> = Vec::new();
    let mut energy = Energy::default();
    for (j, col) in cols.iter().enumerate() {
        if let Col::X(r) = *col {
            let ext = x(j);
            if ext > 1e-8 * target_mol.max(1.0) {
                let rate = all[r].rate();
                let e = energies[r].scaled(ext);
                energy.add(&e);
                steps.push(Step { recipe: r, name: all[r].name, works: all[r].works, extent: ext, hours: ext / rate.extents_per_h, energy: e });
            }
        }
    }
    let mut raw: Vec<(Thing, f64)> = Vec::new();
    let mut free: Vec<(Thing, f64)> = Vec::new();
    let mut shortfall: Vec<(Thing, f64)> = Vec::new();
    let kg = |t: usize, mol: f64| mol * things[t].molar_mass_in(sea).unwrap_or(0.0) / 1000.0;
    let eps = 1e-7 * target_mol.max(1.0);
    for (j, col) in cols.iter().enumerate() {
        match *col {
            Col::Stock(t) if x(j) > eps => raw.push((things[t], kg(t, x(j)))),
            Col::Short(t) if x(j) > eps => {
                if set.unlimited_raw {
                    raw.push((things[t], kg(t, x(j))));
                } else {
                    shortfall.push((things[t], kg(t, x(j))));
                }
            }
            Col::Free(t) if x(j) > eps => free.push((things[t], kg(t, x(j)))),
            _ => {}
        }
    }
    // net production per thing: by-products are what is made beyond the target (and the free sources' draw is not one)
    let mut by_products: Vec<(Thing, f64)> = Vec::new();
    for t in 0..nt {
        let mut net = 0.0;
        for s in &steps {
            let r = &all[s.recipe];
            for &(o, n) in &r.outputs {
                if id_of(&things, o) == t {
                    net += n as f64 * s.extent;
                }
            }
            for &(i, n) in &r.inputs {
                if id_of(&things, i) == t {
                    net -= n as f64 * s.extent;
                }
            }
        }
        if t == tix {
            net -= target_mol;
        }
        if net > 1e-5 * target_mol.max(1.0) {
            by_products.push((things[t], kg(t, net)));
        }
    }
    let heat_col = cols.iter().position(|c| matches!(c, Col::Heat)).unwrap();
    let external = sol.x[heat_col] * target_mol;
    let total_kj = energy.electric_kj + external;

    // ---- an order the works could run them in: a step goes when its inputs are at hand
    let mut at_hand: Vec<(Thing, f64)> = Vec::new();
    let put = |t: Thing, m: f64, at_hand: &mut Vec<(Thing, f64)>| match at_hand.iter_mut().find(|x| x.0 == t) {
        Some(x) => x.1 += m,
        None => at_hand.push((t, m)),
    };
    for (j, col) in cols.iter().enumerate() {
        match *col {
            Col::Stock(t) | Col::Short(t) | Col::Free(t) => put(things[t], x(j), &mut at_hand),
            _ => {}
        }
    }
    let mut ordered: Vec<Step> = Vec::new();
    let mut left = steps;
    while !left.is_empty() {
        let tol = 1e-7 * target_mol.max(1.0);
        let lack = |s: &Step, at_hand: &Vec<(Thing, f64)>| -> f64 {
            all[s.recipe].inputs.iter().map(|&(t, n)| (n as f64 * s.extent - at_hand.iter().find(|x| x.0 == t.canon()).map_or(0.0, |x| x.1)).max(0.0) * t.molar_mass_in(sea).unwrap_or(0.0)).sum()
        };
        let pick = left
            .iter()
            .position(|s| lack(s, &at_hand) <= tol * 1e3)
            // a loop (water to hydrogen to water): the step that lacks the least goes first and the loop closes behind it
            .unwrap_or_else(|| (0..left.len()).min_by(|&i, &j| lack(&left[i], &at_hand).partial_cmp(&lack(&left[j], &at_hand)).unwrap()).unwrap());
        let s = left.remove(pick);
        let r = &all[s.recipe];
        for &(t, n) in &r.inputs {
            if let Some(x) = at_hand.iter_mut().find(|x| x.0 == t.canon()) {
                x.1 = (x.1 - n as f64 * s.extent).max(0.0);
            }
        }
        for &(t, n) in &r.outputs {
            put(t.canon(), n as f64 * s.extent, &mut at_hand);
        }
        ordered.push(s);
    }
    // the start-up charge: run the plan in rounds on what it draws, and see what its loops must be lent to begin
    let mut hand: Vec<(Thing, f64)> = Vec::new();
    for (j, col) in cols.iter().enumerate() {
        if let Col::Stock(t) | Col::Short(t) = *col {
            if x(j) > 0.0 {
                add_to(&mut hand, things[t], x(j));
            }
        }
    }
    let priming: Vec<(Thing, f64)> = match run_batches(&all, &ordered, &mut hand, BATCHES, false) {
        Ok((p, _)) => p.into_iter().map(|(t, mol)| (t, mol * t.molar_mass_in(sea).unwrap_or(0.0) / 1000.0)).filter(|x| x.1 > 1e-9).collect(),
        Err(_) => Vec::new(),
    };
    let mut works_hours: Vec<(&'static str, f64)> = Vec::new();
    for s in &ordered {
        match works_hours.iter_mut().find(|w| w.0 == s.works) {
            Some(w) => w.1 += s.hours,
            None => works_hours.push((s.works, s.hours)),
        }
    }
    raw.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    by_products.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    Ok(Plan { target, amount_kg, steps: ordered, sea: *sea, raw, free, shortfall, by_products, priming, energy, external_heat_kj: external, total_kj, works_hours })
}

fn id_of(things: &[Thing], t: Thing) -> usize {
    let t = t.canon();
    things.iter().position(|&x| x == t).expect("every recipe thing is in the graph")
}

/// The kinds of a plan's text, for a game's ledger or a log.
impl std::fmt::Display for Plan {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "plan: {:.1} kg {}  ({:.2} GJ a tonne: {:.3} GJ electricity, {:.3} GJ external heat of {:.3} GJ heat the steps need)", self.amount_kg, self.target.name(), self.gj_per_tonne(), self.energy.electric_kj / 1e6, self.external_heat_kj / 1e6, self.energy.thermal_kj / 1e6)?;
        for s in &self.steps {
            writeln!(f, "  {:9.2} mol  {}  [{}, {:.2} h]  {:.1} MJ in", s.extent, s.name, s.works, s.hours, s.energy.total_in() / 1e3)?;
        }
        for (t, kg) in &self.raw {
            writeln!(f, "  raw {:10.1} kg {}", kg, t.name())?;
        }
        for (t, kg) in &self.free {
            writeln!(f, "  free {:9.1} kg {}", kg, t.name())?;
        }
        for (t, kg) in &self.shortfall {
            writeln!(f, "  SHORT {:8.1} kg {}", kg, t.name())?;
        }
        for (t, kg) in &self.by_products {
            writeln!(f, "  by-product {:8.1} kg {}", kg, t.name())?;
        }
        for (t, kg) in &self.priming {
            writeln!(f, "  start-up charge {:8.1} kg {}", kg, t.name())?;
        }
        Ok(())
    }
}

/// The vein elements' product, for a game that holds ore metal by element.
pub fn vein_product(e: El) -> Option<Product> {
    Some(match e {
        El::Cu => Product::Copper,
        El::Zn => Product::Zinc,
        El::Pb => Product::Lead,
        El::Sn => Product::Tin,
        El::Ag => Product::Silver,
        El::Au => Product::Gold,
        El::Cr => Product::Chromium,
        El::B => Product::Boron,
        _ => return None,
    })
}
