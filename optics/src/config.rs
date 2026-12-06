//! Physical and numerical parameters (SI units) and their command-line form.

use crate::aperture::DoubleSlit;
use crate::field::Grid;
use std::path::PathBuf;

#[derive(Clone, Debug, PartialEq)]
pub struct Config {
    /// Vacuum wavelength λ (m).
    pub wavelength: f64,
    /// Incident plane-wave amplitude A₀ (√(W/m²)).
    pub amplitude: f64,
    pub slit: DoubleSlit,
    /// Aperture-to-screen distance z (m).
    pub distance: f64,
    pub grid: Grid,
    /// Apply the band limit against transfer-function aliasing.
    pub band_limit: bool,
    pub output_dir: PathBuf,
}

impl Default for Config {
    /// He-Ne laser through a 50 µm / 250 µm double slit, screen at 10 cm,
    /// sampled at 4 µm on an 8.2 mm × 8.2 mm window.
    fn default() -> Self {
        Config {
            wavelength: 632.8e-9,
            amplitude: 1.0,
            slit: DoubleSlit {
                width: 50e-6,
                separation: 250e-6,
                height: 500e-6,
            },
            distance: 0.1,
            grid: Grid {
                nx: 2048,
                ny: 2048,
                dx: 4e-6,
            },
            band_limit: true,
            output_dir: PathBuf::from("out"),
        }
    }
}

pub const USAGE: &str = "\
Parameters (SI units, --name=value):
  --wavelength=632.8e-9    vacuum wavelength λ (m)
  --amplitude=1            incident amplitude A₀ (√(W/m²))
  --slit-width=50e-6       slit width a (m)
  --slit-separation=250e-6 centre-to-centre slit separation d (m)
  --slit-height=500e-6     slit height h (m); `inf` for infinitely long slits
  --distance=0.1           aperture-to-screen distance z (m)
  --nx=2048 --ny=2048      grid size (powers of two); ny=1 needs slit-height=inf
  --dx=4e-6                sampling pitch (m)
  --band-limit=true        band-limit the transfer function (true/false)
  --output=out             output directory";

impl Config {
    /// Parse `--name=value` arguments over the defaults, then validate.
    pub fn from_args(args: impl IntoIterator<Item = String>) -> Result<Config, String> {
        let mut c = Config::default();
        for arg in args {
            let (name, value) = arg
                .strip_prefix("--")
                .and_then(|a| a.split_once('='))
                .ok_or_else(|| format!("expected --name=value, got `{arg}`"))?;
            match name {
                "wavelength" => c.wavelength = number(name, value)?,
                "amplitude" => c.amplitude = number(name, value)?,
                "slit-width" => c.slit.width = number(name, value)?,
                "slit-separation" => c.slit.separation = number(name, value)?,
                "slit-height" => c.slit.height = number(name, value)?,
                "distance" => c.distance = number(name, value)?,
                "nx" => c.grid.nx = number(name, value)?,
                "ny" => c.grid.ny = number(name, value)?,
                "dx" => c.grid.dx = number(name, value)?,
                "band-limit" => c.band_limit = number(name, value)?,
                "output" => c.output_dir = PathBuf::from(value),
                _ => return Err(format!("unknown parameter `--{name}`")),
            }
        }
        c.validate()?;
        Ok(c)
    }

    pub fn validate(&self) -> Result<(), String> {
        let positive = [
            ("wavelength", self.wavelength),
            ("amplitude", self.amplitude),
            ("slit-width", self.slit.width),
            ("slit-separation", self.slit.separation),
            ("distance", self.distance),
            ("dx", self.grid.dx),
        ];
        for (name, v) in positive {
            if !(v.is_finite() && v > 0.0) {
                return Err(format!("--{name} must be positive and finite, got {v}"));
            }
        }
        if self.slit.height.is_nan() || self.slit.height <= 0.0 {
            return Err("--slit-height must be positive (or inf)".into());
        }
        for (name, n) in [("nx", self.grid.nx), ("ny", self.grid.ny)] {
            if !n.is_power_of_two() {
                return Err(format!("--{name} must be a power of two, got {n}"));
            }
        }
        if self.grid.nx < 2 {
            return Err("--nx must be at least 2".into());
        }
        if self.slit.separation <= self.slit.width {
            return Err("--slit-separation must exceed --slit-width".into());
        }
        // Pixels cover [−L/2 − dx/2, L/2 − dx/2] (the grid is centred on
        // sample N/2), so an aperture of extent w fits when w ≤ L − dx.
        let dx = self.grid.dx;
        if self.slit.separation + self.slit.width > self.grid.width() - dx {
            return Err("the slits do not fit in the window nx·dx".into());
        }
        if self.grid.ny == 1 && self.slit.height.is_finite() {
            return Err("ny = 1 models infinitely long slits: set --slit-height=inf".into());
        }
        if self.slit.height.is_finite() && self.slit.height > self.grid.height() - dx {
            return Err("the slit height does not fit in the window ny·dx".into());
        }
        Ok(())
    }
}

fn number<T: std::str::FromStr>(name: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("invalid value `{value}` for --{name}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn defaults_are_valid() {
        assert_eq!(Config::from_args(args(&[])), Ok(Config::default()));
    }

    #[test]
    fn parses_every_parameter() {
        let c = Config::from_args(args(&[
            "--wavelength=500e-9",
            "--amplitude=2",
            "--slit-width=10e-6",
            "--slit-separation=40e-6",
            "--slit-height=inf",
            "--distance=0.05",
            "--nx=1024",
            "--ny=1",
            "--dx=1e-6",
            "--band-limit=false",
            "--output=results",
        ]))
        .unwrap();
        assert_eq!(c.wavelength, 500e-9);
        assert_eq!(c.amplitude, 2.0);
        assert_eq!(c.slit.width, 10e-6);
        assert_eq!(c.slit.separation, 40e-6);
        assert!(c.slit.height.is_infinite());
        assert_eq!(c.distance, 0.05);
        assert_eq!((c.grid.nx, c.grid.ny, c.grid.dx), (1024, 1, 1e-6));
        assert!(!c.band_limit);
        assert_eq!(c.output_dir, PathBuf::from("results"));
    }

    #[test]
    fn rejects_bad_input() {
        for bad in [
            &["wavelength=1"][..],
            &["--color=red"],
            &["--wavelength=abc"],
            &["--wavelength=-1"],
            &["--distance=0"],
            &["--slit-height=nan"],
            &["--nx=1000"],
            &["--nx=1"],
            &["--slit-separation=40e-6"],
            &["--ny=1"],
            &["--dx=1e-7"],
            &["--slit-height=1"],
            // The right slit ends at x = 255 µm, the last pixel at 254 µm.
            &[
                "--nx=128",
                "--ny=1",
                "--slit-height=inf",
                "--slit-separation=460e-6",
            ],
        ] {
            assert!(Config::from_args(args(bad)).is_err(), "{bad:?}");
        }
    }
}
