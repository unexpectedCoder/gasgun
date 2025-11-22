use anyhow::Result;
use core::f64;
use itertools::izip;
use ndarray::{Array1, Axis, s};
use std::{cmp::Ordering, error::Error, path::Path};
use serde::{Deserialize, Serialize};

#[derive(Clone)]
struct State {
    t: f64,
    v: Array1<f64>,
    x: Array1<f64>,
    density: Array1<f64>,
    pressure: Array1<f64>,
    inner_energy: Array1<f64>,
}

/// The Lagrange's coordinates
struct LCoordinate {
    q: Array1<f64>,     // gas in cells
    qi: Array1<f64>,    // interfaces
}

#[derive(Serialize, Debug)]
pub struct Solution {
    t: Vec<f64>,
    v_piston: Vec<f64>,
    x_piston: Vec<f64>,
    p_piston: Vec<f64>,
    p_breech: Vec<f64>,
}

impl Solution {
    pub fn to_csv(&self, path: &Path) -> Result<()> {
        let mut writer = csv::Writer::from_path(path)?;
        writer.write_record([
            "t", "x_piston", "v_piston", "p_piston", "p_breech"
        ])?;
        
        let zipped = izip!(
            &self.t,
            &self.x_piston,
            &self.v_piston,
            &self.p_piston,
            &self.p_breech
        );
        for (ti, xi, vi, p_pi, p_bi) in zipped {
            writer.write_record(&[
                ti.to_string(),
                xi.to_string(),
                vi.to_string(),
                p_pi.to_string(),
                p_bi.to_string()
            ])?;
        }

        writer.flush()?;
        Ok(())
    }
}

/// Helper data structure for the Lagrange problem initialization
#[derive(Deserialize, Debug)]
pub struct Task {
    piston_mass: f64,
    piston_coordinate: f64,
    tube_diameter: f64,
    tube_len: f64,
    pressure: f64,
    gas_const: f64,
    k: f64,
    temperature: f64,
    ku: f64,
    n_mesh_cells: usize,
}

impl Task {
    pub fn from_csv(path: &Path) -> Result<Self, Box<dyn Error>> {
        let mut reader = csv::Reader::from_path(path)?;
        if let Some(result) = reader.deserialize().next() {
            let data: Task = result?;
            return Ok(data);
        }
        Err("No record found in CSV file".into())
    }

    /// Solves the Lagrange problem in Lagrange mass coordinate
    /// using the von Neumann numerical method
    pub fn solve(&self) -> Solution {
        let lc = self.get_lagrange_coordinates();
        let mut state = self.get_initial_state();
        let mut x_piston = self.piston_coordinate;

        let capacity: usize = 200;
        let mut t_store = Vec::with_capacity(capacity);
        let mut x_piston_store = Vec::with_capacity(capacity);
        let mut v_piston_store = Vec::with_capacity(capacity);
        let mut p_piston_store = Vec::with_capacity(capacity);
        let mut p_breech_store = Vec::with_capacity(capacity);

        x_piston_store.push(x_piston);
        v_piston_store.push(0.);
        p_piston_store.push(self.pressure);
        p_breech_store.push(self.pressure);

        while x_piston < self.tube_len {
            let u = 0.5 * (
                &state.v.slice(s![1..]) + &state.v.slice(s![..-1])
            );
            let tau = self.calc_tau(&state, &u);
            state = self.calc_step(&state, &lc, tau);
            x_piston = *state.x.last().unwrap();

            t_store.push(state.t);
            x_piston_store.push(x_piston);
            v_piston_store.push(*state.v.last().unwrap());
            p_piston_store.push(*state.pressure.last().unwrap());
            p_breech_store.push(*state.pressure.first().unwrap());

            // break;
        }

        Solution {
            t: t_store,
            v_piston: v_piston_store,
            x_piston: x_piston_store,
            p_piston: p_piston_store,
            p_breech: p_breech_store
        }
    }

    /// Implements the von Neumann numerical method
    /// 
    /// * `q` is the Lagrange's coordinate (a gas cell mass) [kg]
    /// * `tau` is a time step [sec]
    /// * `state` is the current state of the system
    fn calc_step(&self, state: &State, lc: &LCoordinate, tau: f64) -> State {
        let v = &state.v;
        let x = &state.x;
        let rho = &state.density;
        let p = &state.pressure;
        let inner_e = &state.inner_energy;

        let dp = p.diff(1, Axis(0));
        let q =
            &lc.q.slice(s![1..]) + &lc.qi.slice(s![1..-1]);
        let area = 0.25 * f64::consts::PI * self.tube_diameter.powi(2);

        let ni = lc.qi.len();

        // Velocity updating
        let v_s = v.slice(s![1..-1]);
        let mut v_new: Array1<f64> = Array1::default((ni,));
        let mut v_new_s = 
            v_new.slice_mut(s![1..-1]);
        v_new_s.assign(&(&v_s - area * tau * &dp / &q));
        let last = ni - 1;
        let p_last = *p.last().unwrap();
        let q_last = *lc.q.last().unwrap();
        v_new[last] = v[last] + area * tau * p_last / (
            0.5 * q_last + self.piston_mass
        );

        // Coordinates updating
        let x_new = x + tau * &v_new;

        // Density updating
        let dx = x_new.diff(1, Axis(0));
        let rho_new = &lc.q / (area * &dx);

        // Inner energy updating
        let dv = v_new.diff(1, Axis(0));
        let coeff =
            dv * tau * area * (self.k - 1.);
        let num = inner_e * (
            2. * &lc.q - &coeff * rho
        );
        let denom =
            2. * &lc.q + &coeff * &rho_new;
        let inner_e_new = num / denom;

        // Pressure updating
        let p_new = 
            (self.k - 1.) * &inner_e_new * &rho_new;

        State {
            t: state.t + tau,
            v: v_new,
            x: x_new,
            density: rho_new,
            pressure: p_new,
            inner_energy: inner_e_new
        }
    }

    fn calc_tau(&self, state: &State, u: &Array1<f64>) -> f64 {
        let c = self.calc_sonic(state);
        let t =
            state.x.diff(1, Axis(0)) / (c + u.abs());
        let t_min =
            t.iter().min_by(
                |a, b| a.partial_cmp(b).unwrap_or(
                    Ordering::Less
                )
            ).unwrap();
        self.ku * t_min
    }

    /// Calculates the sonic speed
    /// by adiabatic `k`, pressure `p` and density `rho`
    fn calc_sonic(&self, state: &State) -> Array1<f64> {
        (self.k * &state.pressure / &state.density).sqrt()
    }

    /// Init the Lagrange problem
    fn get_lagrange_coordinates(&self) -> LCoordinate {
        let rho = self.pressure / (self.gas_const * self.temperature);
        let area = 0.25 * f64::consts::PI * self.tube_diameter.powi(2);
        let m = self.piston_coordinate * area * rho / (
            self.n_mesh_cells as f64
        );

        let q = Array1::from_elem(
            (self.n_mesh_cells,), m
        );
        let mut qi: Array1<f64> = Array1::zeros(
            (self.n_mesh_cells + 1,)
        );
        qi[self.n_mesh_cells] = self.piston_mass;

        LCoordinate { q, qi }
    }

    fn get_initial_state(&self) -> State {
        let nv = self.n_mesh_cells;
        let ni = nv + 1;

        let v = Array1::zeros((ni,));
        let x = Array1::linspace(
            0., self.piston_coordinate, ni
        );
        let rho = self.pressure / (self.gas_const * self.temperature);
        let density = Array1::from_elem(
            (nv,), rho
        );
        let pressure = Array1::from_elem(
            (nv,), self.pressure
        );
        let inner_energy = Array1::from_elem(
            (nv,), self.pressure / ((self.k - 1.) * rho)
        );

        State { t: 0., v, x, density, pressure, inner_energy }
    }
}
