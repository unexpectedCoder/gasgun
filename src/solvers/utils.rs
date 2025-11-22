use anyhow::Result;
use itertools::izip;
use ndarray::Array1;
use serde::{Deserialize, Serialize};
use std::{error::Error, f64, path::Path};

/// Current state of the system
#[derive(Clone)]
pub struct State {
    pub t: f64,                     // current time
    pub v: Array1<f64>,             // speed of interfaces
    pub x: Array1<f64>,             // coordinates of interfaces
    pub density: Array1<f64>,       // density in cells
    pub pressure: Array1<f64>,      // pressure in cells
    pub inner_energy: Array1<f64>,  // inner energy in cells
    pub iteration: usize            // current iteration
}

/// The Lagrange coordinates of gas cells `q` and cells interfaces `qi`
pub struct LagrangeCoordinate {
    pub q: Array1<f64>,     // mass of gas in cells
    pub qi: Array1<f64>,    // mass of interfaces
}

/// Helper data structure for the Lagrange problem initialization
#[derive(Deserialize, Debug)]
pub struct Task {
    pub piston_mass: f64,
    pub piston_coordinate: f64,     // initial piston coordinate
    pub tube_diameter: f64,
    pub tube_len: f64,
    pub pressure: f64,              // initial pressure
    pub gas_const: f64,             // gas constant R
    pub k: f64,                     // adiabatic k
    pub temperature: f64,           // initial temperature
    pub ku: f64,                    // the Kurant number
    pub n_mesh_cells: usize,        // number of cells (volumes)
}

impl Task {
    /// Creates new `Task`'s instance
    pub fn new((piston_mass, piston_coordinate): (f64, f64),
               (tube_diameter, tube_len): (f64, f64),
               gas: Gas,
               ku: f64,
               n_mesh_cells: usize) -> Self {
        let (pressure, temperature, k, gas_const) =
        match gas {
            Gas::N2 { press, temp } => (press, temp, 1.4, 297.),
            Gas::NH3 {press, temp} => (press, temp, 1.31, 488.),
            Gas::H2 {press, temp} => (press, temp, 1.4, 4125.),
            Gas::Air {press, temp} => (press, temp, 1.4, 287.),
            Gas::He {press, temp} => (press, temp, 1.67, 2078.),
            Gas::CO {press, temp} => (press, temp, 1.4, 297.),
            Gas::CO2 {press, temp} => (press, temp, 1.3, 197.),
        };
        Self {
            piston_mass,
            piston_coordinate,
            tube_diameter,
            tube_len,
            pressure,
            gas_const,
            k,
            temperature,
            ku,
            n_mesh_cells,
        }
    }

    /// Reads task's parameters from given CSV file on `path`
    pub fn from_csv(path: &Path) -> Result<Self, Box<dyn Error>> {
        let mut reader = csv::Reader::from_path(path)?;
        if let Some(result) = reader.deserialize().next() {
            let data: Task = result?;
            return Ok(data);
        }
        Err("No record found in CSV file".into())
    }

    /// Calculates the area of the tube's cross-section
    pub fn calc_tube_area(&self) -> f64 {
        0.25 * f64::consts::PI * self.tube_diameter.powi(2)
    }

    /// Calculates the gas initial density
    pub fn calc_gas_density(&self) -> f64 {
        self.pressure / (self.gas_const * self.temperature)
    }

    /// Calculates the gas mass
    pub fn calc_gas_mass(&self) -> f64 {
        self.calc_gas_density() * self.calc_tube_area() * self.piston_coordinate
    }

    /// Calculates the gas initial inner energy
    pub fn calc_gas_inner_energy(&self) -> f64 {
        self.pressure / ((self.k - 1.) * self.calc_gas_density())
    }
}

/// Solution of the Lagrange problem
#[derive(Serialize, Debug)]
pub struct Solution {
    t: Vec<f64>,        // time array
    v_piston: Vec<f64>, // piston speed v_p(t)
    x_piston: Vec<f64>, // piston coordinate x_p(t)
    p_piston: Vec<f64>, // pressure on piston p_p(t)
    p_breech: Vec<f64>, // pressure on tube breech p_b(t)
    x: Vec<f64>,        // mesh nodes coordinates at the end
    v: Vec<f64>,        // mesh nodes speed distribution v(x)
    p: Vec<f64>,        // pressure distribution at the end p(x)
    rho: Vec<f64>,      // gas density
    e: Vec<f64>,        // gas inner energy
}

impl Solution {
    /// Creates new Solution's instance
    /// 
    /// ## Parameters
    /// 
    /// * `t` - time array of the process.
    /// * `v_piston` - piston's speed at time `t`.
    /// * `x_piston` - piston's coordinate at time `t`
    /// * `p_piston` - pressure near the piston at time `t`.
    /// * `p_breech` - pressure near the tube's breech at time `t`.
    pub fn new(t: Vec<f64>,
               v_piston: Vec<f64>,
               x_piston: Vec<f64>,
               p_piston: Vec<f64>,
               p_breech: Vec<f64>,
               x: Vec<f64>,
               v: Vec<f64>,
               p: Vec<f64>,
               rho: Vec<f64>,
               e: Vec<f64>) -> Self {
        Self { t, v_piston, x_piston, p_piston, p_breech, x, v, p, rho, e }
    }

    /// Saves the solution into CSV file on given `path`
    pub fn to_csv(&self, path_time: &Path, path_mesh: &Path) -> Result<()> {
        self.to_csv_time(path_time)?;
        self.to_csv_mesh(path_mesh)?;
        Ok(())
    }

    fn to_csv_time(&self, path: &Path) -> Result<()> {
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

    fn to_csv_mesh(&self, path: &Path) -> Result<()> {
        let mut writer = csv::Writer::from_path(path)?;
        writer.write_record(["x", "v", "p", "rho", "e"])?;
        
        let zipped = izip!(
            &self.x,
            &self.v,
            &self.p,
            &self.rho,
            &self.e
        );
        for (xi, vi, pi, rhoi, ei) in zipped {
            writer.write_record(&[
                xi.to_string(),
                vi.to_string(),
                pi.to_string(),
                rhoi.to_string(),
                ei.to_string()
            ])?;
        }

        writer.flush()?;
        Ok(())
    }
}

/// Gases enum
pub enum Gas {
    N2 { press: f64, temp: f64 },
    NH3 { press: f64, temp: f64 },
    H2 { press: f64, temp: f64 },
    Air { press: f64, temp: f64 },
    He { press: f64, temp: f64 },
    CO { press: f64, temp: f64 },
    CO2 { press: f64, temp: f64 }
}
