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
               p_breech: Vec<f64>) -> Self {
        Self { t, v_piston, x_piston, p_piston, p_breech }
    }

    /// Saves the solution into CSV file on given `path`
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
