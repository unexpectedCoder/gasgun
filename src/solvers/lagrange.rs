use core::f64;
use ndarray::{Array1, Axis, s};
use std::cmp::Ordering;

use super::utils::{LagrangeCoordinate as LC, Solution, State, Task};

/// Solver of the Lagrange problem that applies the von Neumann numeric scheme
/// 
/// ## Fields
/// 
/// * `n_cells` - number of mesh volumes.
/// * `ku` - the Kurant number.
/// * `schumann` - the Schumann's filter coefficient.
/// * `w` - time step smoothing parameter.
/// * `max_iters` - max number of iterations.
/// * `termination` - function of termination condition.
pub struct Solver
{
    pub n_cells: usize,
    pub ku: f64,
    pub schumann: f64,
    pub w: f64,
    pub max_iters: usize,
    pub termination: Box<dyn Fn(&Task, &State) -> bool>,
}

impl Solver {
    /// Creates solver with default parameters.
    /// The solution will stop when the piston reaches the end of the tube
    /// 
    /// ## Example
    /// 
    /// ### Init
    /// 
    /// ```
    /// use gasgun::LagrangeSolver;
    /// 
    /// let solver = LagrangeSolver::new_with_len_termination(20_000);
    /// assert!(solver.n_cells == 300);
    /// assert!(solver.ku == 0.8);
    /// assert!(solver.schumann == 40.);
    /// assert!(solver.w == 1.5);
    /// assert!(solver.max_iters == 20_000);
    /// ```
    pub fn new_with_len_termination(max_iters: usize) -> Self {
        let termination = Box::new(
            move |task: &Task, st: &State| {
                *st.x.last().unwrap() > task.tube_len
                || st.iteration == max_iters
            }
        );
        Self {
            n_cells: 300,
            ku: 0.8,
            schumann: 40.,
            w: 1.5,
            max_iters,
            termination,
        }
    }

    /// Creates solver with default parameters.
    /// The solution will stop when time reaches given `until` moment
    /// 
    /// ## Example
    /// 
    /// ### Init
    /// 
    /// ```
    /// use gasgun::LagrangeSolver;
    /// 
    /// let solver = LagrangeSolver::new_with_time_termination(0.0007);
    /// assert!(solver.n_cells == 300);
    /// assert!(solver.ku == 0.8);
    /// assert!(solver.schumann == 40.);
    /// assert!(solver.w == 1.5);
    /// assert!(solver.max_iters == 10_000);
    /// ```
    pub fn new_with_time_termination(until: f64) -> Self {
        let max_iters = 10_000;
        let termination = Box::new(
            move |_: &Task, st: &State| st.t > until
        );
        Self {
            n_cells: 300,
            ku: 0.8,
            schumann: 40.,
            w: 1.5,
            max_iters,
            termination,
        }
    }

    /// Creates solver with default parameters.
    /// The solution will stop when `termination` function gives true
    /// or iterations exceed `max_iters`
    /// 
    /// ## Example
    /// 
    /// ### Init
    /// 
    /// ```
    /// use gasgun::{LagrangeSolver, State, Task};
    /// 
    /// let v_required = 100.;
    /// let termination = Box::new(
    ///     move |_: &Task, st: &State|
    ///         *st.v.last().unwrap() > v_required
    /// );
    /// let solver = LagrangeSolver::new_with_termination(termination, 30_000);
    /// assert!(solver.n_cells == 300);
    /// assert!(solver.ku == 0.8);
    /// assert!(solver.schumann == 40.);
    /// assert!(solver.w == 1.5);
    /// assert!(solver.max_iters == 30_000);
    /// ```
    pub fn new_with_termination(
        termination: Box<dyn Fn(&Task, &State) -> bool>,
        max_iters: usize
    ) -> Self {
        let termination = Box::new(
            move |t: &Task, st: &State|
                termination(t, st) || st.iteration == max_iters
        );
        Self {
            n_cells: 300,
            ku: 0.8,
            schumann: 40.,
            w: 1.5,
            max_iters,
            termination,
        }
    }

    /// Solves the Lagrange problem in Lagrange mass coordinate
    /// using data from `task` and applying the von Neumann numerical method.
    /// Solution continues until termination event.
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

        let mut tau: f64;
        let mut tau_prev = 0.;
        for i in 0.. {
            let u = 0.5 * (
                &state.v.slice(s![1..]) + &state.v.slice(s![..-1])
            );
            tau = self.calc_tau(&state, &u, task.k, task.ku);

            // Time step smoothing
            if i > 0 && tau > self.w * tau_prev {
                tau = self.w * tau_prev;
            }
            tau_prev = tau;

            self.calc_step(&mut state, task, &lc, tau);
            state.iteration = i;
            x_piston = *state.x.last().unwrap();

            // Speed smoothing (Schumann's filter applying)
            let v_b =
                state.v.slice(s![..-2]);
            let v_f =
                state.v.slice(s![2..]);
            let v_m =
                state.v.slice(s![1..-1]);
            let smoothed =
                1. / (self.schumann + 2.) * (
                    &v_b + self.schumann * &v_m + &v_f
                );
            state.v.slice_mut(s![1..-1]).assign(&smoothed);

            t_store.push(state.t);
            x_piston_store.push(x_piston);
            v_piston_store.push(*state.v.last().unwrap());
            p_piston_store.push(*state.pressure.last().unwrap());
            p_breech_store.push(*state.pressure.first().unwrap());

            if (self.termination)(task, &state) {
                break;
            }
        }

        Solution::new(
            t_store,
            v_piston_store,
            x_piston_store,
            p_piston_store,
            p_breech_store,
            state.x.to_vec(),
            state.v.to_vec(),
            state.pressure.to_vec(),
            state.density.to_vec(),
            state.inner_energy.to_vec()
        )
    }

    fn calc_step(&self, state: &mut State, task: &Task, lc: &LC, tau: f64) {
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

        // Update current state
        state.t += tau;
        state.v = v_new;
        state.x = x_new;
        state.density = rho_new;
        state.pressure = p_new;
        state.inner_energy = inner_e_new;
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
        State { t: 0., v, x, density, pressure, inner_energy, iteration: 0 }
    }
}
