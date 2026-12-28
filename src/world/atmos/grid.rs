//! The grid the air is stepped on: columns on a regular map (or a latitude-
//! longitude one), layers of fixed height, the ground cutting the lowest layer
//! of each column (cells shaved, none thinner than `MIN_FILL` of a layer), the
//! reference atmosphere, and the open face of each cell wall (what the air can
//! flow through).

use super::thermo::{reference, Reference, Sat};

/// The least share of a layer a column's lowest air cell may fill; thinner and
/// the ground is moved to the layer's edge (judgment: shaved cells smaller than a
/// third of their layer make the time step impossibly short).
pub const MIN_FILL: f64 = 0.3;

pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub nc: usize,
    /// North-south spacing, m, and the east-west width of each row's cells (at their middle) and of each row's north face, m.
    pub dy: f64,
    pub dxr: Vec<f64>,
    pub dxn: Vec<f64>,
    /// Coriolis parameter at each row's middle and at its north face, 1/s.
    pub fc: Vec<f64>,
    pub fn_: Vec<f64>,
    /// The north face of the last row is a wall (the poles of a globe).
    pub wall_north: bool,
    pub reference: Reference,
    /// The ground each column's air sees, m (the true height moved to a shaved cell's edge), and the first layer with air in it.
    pub ground: Vec<f64>,
    pub kg: Vec<usize>,
    /// Open thickness of each cell, of each cell's east and north wall, m: [k * nc + c].
    pub a: Vec<f64>,
    pub au: Vec<f64>,
    pub av: Vec<f64>,
    /// Neighbours: east, west, north, south (periodic: a wall has no open thickness).
    pub ie: Vec<u32>,
    pub iw: Vec<u32>,
    pub inn: Vec<u32>,
    pub is_: Vec<u32>,
}

pub struct GridSpec<'a> {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub zf: &'a [f64],
    pub g: f64,
    pub p_surface: f64,
    pub t_surface: f64,
    pub lapse: f64,
    pub t_strat: f64,
    /// Ground height of each column, m above the sea.
    pub height: &'a [f64],
    /// Coriolis parameter at the middle of the domain's rows (a constant, an f-plane), 1/s.
    pub f0: f64,
}

impl Grid {
    pub fn new(sat: &Sat, s: &GridSpec) -> Grid {
        let (nx, ny, nz) = (s.nx, s.ny, s.zf.len() - 1);
        let nc = nx * ny;
        let reference = reference(sat, s.zf, s.g, s.p_surface, s.t_surface, s.lapse, s.t_strat);
        let mut ie = vec![0u32; nc];
        let mut iw = vec![0u32; nc];
        let mut inn = vec![0u32; nc];
        let mut is_ = vec![0u32; nc];
        for j in 0..ny {
            for i in 0..nx {
                let c = j * nx + i;
                ie[c] = (j * nx + (i + 1) % nx) as u32;
                iw[c] = (j * nx + (i + nx - 1) % nx) as u32;
                inn[c] = (((j + 1) % ny) * nx + i) as u32;
                is_[c] = (((j + ny - 1) % ny) * nx + i) as u32;
            }
        }
        let mut g = Grid {
            nx,
            ny,
            nz,
            nc,
            dy: s.dx,
            dxr: vec![s.dx; ny],
            dxn: vec![s.dx; ny],
            fc: vec![s.f0; ny],
            fn_: vec![s.f0; ny],
            wall_north: false,
            reference,
            ground: vec![0.0; nc],
            kg: vec![0; nc],
            a: vec![0.0; nz * nc],
            au: vec![0.0; nz * nc],
            av: vec![0.0; nz * nc],
            ie,
            iw,
            inn,
            is_,
        };
        g.set_ground(s.height);
        g
    }

    /// Cut the ground into the layers.
    pub fn set_ground(&mut self, height: &[f64]) {
        let (nz, nc) = (self.nz, self.nc);
        let zf = self.reference.zf.clone();
        let ztop = zf[nz];
        for c in 0..nc {
            let h = height[c].clamp(0.0, ztop - 3.0 * self.reference.dz[nz - 1]);
            let mut k = 0;
            while k + 1 < nz && zf[k + 1] <= h {
                k += 1;
            }
            let partial = zf[k + 1] - h;
            if partial < MIN_FILL * self.reference.dz[k] {
                self.ground[c] = zf[k + 1];
                self.kg[c] = k + 1;
            } else {
                self.ground[c] = h;
                self.kg[c] = k;
            }
        }
        self.refresh_walls();
    }

    pub fn refresh_walls(&mut self) {
        let (nz, nc, nx, ny) = (self.nz, self.nc, self.nx, self.ny);
        let zf = &self.reference.zf;
        for k in 0..nz {
            for c in 0..nc {
                let (g, e, n) = (self.ground[c], self.ground[self.ie[c] as usize], self.ground[self.inn[c] as usize]);
                let lo = zf[k];
                let hi = zf[k + 1];
                self.a[k * nc + c] = (hi - lo.max(g)).max(0.0);
                self.au[k * nc + c] = (hi - lo.max(g).max(e)).max(0.0);
                self.av[k * nc + c] = (hi - lo.max(g).max(n)).max(0.0);
            }
        }
        if self.wall_north {
            let j = ny - 1;
            for k in 0..nz {
                for i in 0..nx {
                    self.av[k * nc + j * nx + i] = 0.0;
                }
            }
        }
    }

    /// Row of column `c`.
    #[inline]
    pub fn row(&self, c: usize) -> usize {
        c / self.nx
    }

    /// Total open depth of each east and north wall (the Poisson conductances).
    pub fn conductances(&self) -> (Vec<f64>, Vec<f64>) {
        let (nz, nc) = (self.nz, self.nc);
        let mut bx = vec![0.0; nc];
        let mut by = vec![0.0; nc];
        for k in 0..nz {
            for c in 0..nc {
                bx[c] += self.au[k * nc + c];
                by[c] += self.av[k * nc + c];
            }
        }
        for c in 0..nc {
            let j = self.row(c);
            bx[c] *= self.dy / self.dxr[j];
            by[c] *= self.dxn[j] / self.dy;
        }
        (bx, by)
    }

    /// Horizontal area of a cell of row `j`, m2.
    #[inline]
    pub fn area(&self, j: usize) -> f64 {
        self.dxr[j] * self.dy
    }

    /// Mass of air in a cell, kg (the reference density times its open volume).
    #[inline]
    pub fn cell_mass(&self, k: usize, c: usize) -> f64 {
        self.reference.rho[k] * self.a[k * self.nc + c] * self.area(self.row(c))
    }
}
