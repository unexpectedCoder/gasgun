use core::f64;
use ndarray::{Array1, Axis, s};
use std::cmp::Ordering;

use super::utils::{LagrangeCoordinate as LC, Solution, State, Task};

pub struct Solver {
}

impl Solver {
    /// Creates solver with default parameters
    pub fn default() -> Self {
        Self {}
    }

    /// Solves the Lagrange problem in Lagrange mass coordinate
    /// using data from `task` and applying the von Neumann numerical method
    pub fn solve(&self, task: &Task) -> Solution {
        let lc = self.get_lagrange_coordinates(task);
        let mut state = self.get_initial_state(task);
        let mut x_piston = task.piston_coordinate;

        let capacity: usize = 200;
        let mut t_store = Vec::with_capacity(capacity);
        let mut x_piston_store = Vec::with_capacity(capacity);
        let mut v_piston_store = Vec::with_capacity(capacity);
        let mut p_piston_store = Vec::with_capacity(capacity);
        let mut p_breech_store = Vec::with_capacity(capacity);

        x_piston_store.push(x_piston);
        v_piston_store.push(0.);
        p_piston_store.push(task.pressure);
        p_breech_store.push(task.pressure);

        while x_piston < task.tube_len {
            let u = 0.5 * (
                &state.v.slice(s![1..]) + &state.v.slice(s![..-1])
            );
            let tau = self.calc_tau(&state, &u, task.k, task.ku);
            state = self.calc_step(task, &state, &lc, tau);
            x_piston = *state.x.last().unwrap();

            t_store.push(state.t);
            x_piston_store.push(x_piston);
            v_piston_store.push(*state.v.last().unwrap());
            p_piston_store.push(*state.pressure.last().unwrap());
            p_breech_store.push(*state.pressure.first().unwrap());
        }

        Solution::new(
            t_store,
            v_piston_store,
            x_piston_store,
            p_piston_store,
            p_breech_store
        )
    }

    fn calc_step(&self, task: &Task, state: &State, lc: &LC, tau: f64) -> State {
        // Implements the von Neumann numerical method
        // - `q` is the Lagrange's coordinate (a gas cell mass) [kg]
        // - `tau` is a time step [sec]
        // - `state` is the current state of the system
        let v = &state.v;
        let x = &state.x;
        let rho = &state.density;
        let p = &state.pressure;
        let inner_e = &state.inner_energy;

        let dp = p.diff(1, Axis(0));
        let q =
            &lc.q.slice(s![1..]) + &lc.qi.slice(s![1..-1]);
        let area = task.calc_tube_area();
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
            0.5 * q_last + task.piston_mass
        );

        // Coordinates updating
        let x_new = x + tau * &v_new;

        // Density updating
        let dx = x_new.diff(1, Axis(0));
        let rho_new = &lc.q / (area * &dx);

        // Inner energy updating
        let dv = v_new.diff(1, Axis(0));
        let coeff =
            dv * tau * area * (task.k - 1.);
        let num = inner_e * (
            2. * &lc.q - &coeff * rho
        );
        let denom =
            2. * &lc.q + &coeff * &rho_new;
        let inner_e_new = num / denom;

        // Pressure updating
        let p_new = 
            (task.k - 1.) * &inner_e_new * &rho_new;

        State {
            t: state.t + tau,
            v: v_new,
            x: x_new,
            density: rho_new,
            pressure: p_new,
            inner_energy: inner_e_new
        }
    }

    fn calc_tau(&self, state: &State, u: &Array1<f64>, k: f64, ku: f64) -> f64 {
        let c = self.calc_sonic(state, k);
        let t =
            state.x.diff(1, Axis(0)) / (c + u.abs());
        let t_min =
            t.iter().min_by(
                |a, b| a.partial_cmp(b).unwrap_or(
                    Ordering::Less
                )
            ).unwrap();
        ku * t_min
    }

    /// Calculates the sonic speed
    /// by adiabatic `k`, pressure `p` and density `rho`
    fn calc_sonic(&self, state: &State, k: f64) -> Array1<f64> {
        (k * &state.pressure / &state.density).sqrt()
    }

    fn get_lagrange_coordinates(&self, task: &Task) -> LC {
        // Init the Lagrange problem
        let m = task.calc_gas_mass() / (task.n_mesh_cells as f64);
        // Full arrays
        let q = Array1::from_elem(
            (task.n_mesh_cells,), m
        );
        let mut qi: Array1<f64> = Array1::zeros(
            (task.n_mesh_cells + 1,)
        );
        qi[task.n_mesh_cells] = task.piston_mass;
        LC { q, qi }
    }

    fn get_initial_state(&self, task: &Task) -> State {
        let nv = task.n_mesh_cells;
        let ni = nv + 1;
        let v = Array1::zeros((ni,));
        let x = Array1::linspace(
            0., task.piston_coordinate, ni
        );
        let density = Array1::from_elem(
            (nv,), task.calc_gas_density()
        );
        let pressure = Array1::from_elem(
            (nv,), task.pressure
        );
        let inner_energy = Array1::from_elem(
            (nv,), task.calc_gas_inner_energy()
        );
        State { t: 0., v, x, density, pressure, inner_energy }
    }
}
