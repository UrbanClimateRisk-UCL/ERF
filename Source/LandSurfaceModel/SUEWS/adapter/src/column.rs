use crate::Result;
use serde_yaml::Value;
use sha2::{Digest, Sha256};
use std::path::Path;
use std::sync::{Arc, Mutex, Weak};
use suews_bridge as bridge;

pub const DT: i32 = 300;
pub type Stamp = [i32; 4];

pub fn minutes([year, doy, hour, minute]: Stamp) -> Result<i64> {
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    if !(1..=9999).contains(&year)
        || !(1..=365 + i32::from(leap)).contains(&doy)
        || !(0..24).contains(&hour)
        || !(0..60).contains(&minute)
        || minute % 5 != 0
    {
        return Err(format!(
            "invalid five-minute interval end {year}/{doy} {hour}:{minute}"
        ));
    }
    let y = i64::from(year - 1);
    let day = y * 365 + y / 4 - y / 100 + y / 400 + i64::from(doy - 1);
    Ok(day * 1440 + i64::from(hour * 60 + minute))
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Forcing {
    year: i32,
    doy: i32,
    hour: i32,
    minute: i32,
    wind_ms: f64,
    rh_pct: f64,
    tair_c: f64,
    pressure_hpa: f64,
    rain_mm: f64,
    sw_down: f64,
    lw_down: f64,
}

impl Forcing {
    fn block(self, stamp: Stamp) -> Result<Vec<f64>> {
        use bridge::SuewsField::*;
        // In-memory units, including pressure in hPa. Use the pinned SuPy
        // registry ranges and reject missing values in every required field.
        let mut row = vec![-999.0; 32];
        row[..4].copy_from_slice(&stamp.map(f64::from));
        for (field, x, min, max) in [
            (u, self.wind_ms, 0.01, 60.),
            (rh, self.rh_pct, 0.0001, 105.),
            (temp_c, self.tair_c, -60., 90.),
            (pres, self.pressure_hpa, 680., 1300.),
            (rain, self.rain_mm, 0., f64::MAX),
            (kdown, self.sw_down, 0., 1400.),
            (ldown, self.lw_down, 100., 600.),
        ] {
            if !(min..=max).contains(&x) {
                return Err(format!("{} out of range: {x}", field.name()));
            }
            row[field.index()] = x;
        }
        // SuPy assembles the modelled soil deficit slot separately.
        row[xsmd.index()] = 0.;
        Ok(row)
    }
}

#[repr(C)]
pub struct Flux {
    qh: f64,
    qe: f64,
    qs: f64,
    qn: f64,
    qf: f64,
    evap_mm: f64,
    runoff_mm: f64,
    tsurf_c: f64,
    albedo: f64,
    z0m: f64,
    zdm: f64,
    ustar: f64,
    lw_up: f64,
    sw_up: f64,
}

impl Flux {
    fn decode(output: &[f64]) -> Result<Self> {
        // Zero-based data ordinals in the pin's SUEWS output group, after
        // its five calendar fields. Checked by name against SuPy in tests.
        let data = &output[bridge::OUTPUT_DATETIME_COLS..bridge::OUTPUT_SUEWS_COLS];
        let get = |i: usize| {
            let x = data[i];
            if !x.is_finite() || x == -999. {
                return Err(format!("missing SUEWS output at data ordinal {i}"));
            }
            Ok(x)
        };
        let x = Self {
            qh: get(7)?,
            qe: get(8)?,
            qs: get(6)?,
            qn: get(4)?,
            qf: get(5)?,
            evap_mm: get(14)?,
            runoff_mm: get(15)?,
            tsurf_c: get(78)?,
            albedo: get(48)?,
            z0m: get(51)?,
            zdm: get(52)?,
            ustar: get(54)?,
            lw_up: get(3)?,
            sw_up: get(1)?,
        };
        if !(0.0..=1.0).contains(&x.albedo) || x.z0m <= 0. || x.ustar < 0. {
            return Err("invalid SUEWS albedo, roughness or friction velocity".into());
        }
        Ok(x)
    }
}

pub struct Site {
    pub yaml: String,
    pub hash: String,
    pub cfg: bridge::RunConfig,
}

impl Site {
    fn read(path: &Path, grid: i32) -> Result<Arc<Self>> {
        // Share immutable inputs across a run of like columns. Check bytes
        // on each create so editing a file never silently reuses old inputs.
        static RECENT: Mutex<Weak<Site>> = Mutex::new(Weak::new());
        let source =
            std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let hash = format!("{:x}", Sha256::digest(source.as_bytes()));
        // Hold the lock only while reading or replacing the weak reference.
        // Distinct sites can be parsed concurrently.
        let recent = || RECENT.lock().map_err(|_| "configuration cache poisoned");
        if let Some(site) = recent()?.upgrade() {
            if site.hash == hash && site.cfg.site_scalars.gridiv == grid {
                return Ok(site);
            }
        }
        let mut doc: Value = serde_yaml::from_str(&source).map_err(|e| e.to_string())?;
        let sites = doc
            .get_mut("sites")
            .and_then(Value::as_sequence_mut)
            .ok_or("expected sites list")?;
        let mut ids = std::collections::HashSet::new();
        for site in sites.iter() {
            let id = site["gridiv"]
                .as_i64()
                .and_then(|x| i32::try_from(x).ok())
                .ok_or("invalid gridiv")?;
            if !ids.insert(id) {
                return Err(format!("duplicate gridiv {id}"));
            }
        }
        sites.retain(|s| s["gridiv"].as_i64() == Some(grid.into()));
        let selected = sites
            .first()
            .ok_or_else(|| format!("no site with gridiv {grid}"))?;
        for dim in ["nlayer", "ndepth"] {
            let n = &selected["properties"]["vertical_layers"][dim];
            if !n.is_null() && !matches!(n.get("value").unwrap_or(n).as_i64(), Some(1..=256)) {
                return Err(format!("unsupported {dim}"));
            }
        }
        let yaml = serde_yaml::to_string(&doc).map_err(|e| e.to_string())?;
        let cfg = bridge::load_run_config_from_value(&mut doc)?;
        let s = &cfg.site_scalars;
        if s.gridiv != grid || cfg.timer.tstep != DT || cfg.config.forcing_timestamp_reference != 0
        {
            return Err("expected selected grid, tstep 300 and local standard time".into());
        }
        if !(-90.0..=90.).contains(&s.lat)
            || !(-180.0..=180.).contains(&s.lon)
            || !(-12.0..=14.).contains(&s.timezone)
            || s.surfacearea <= 0.
        {
            return Err("invalid coordinates, time zone or surface area".into());
        }
        if s.sfr_surf.iter().any(|f| !(0.0..=1.).contains(f))
            || (s.sfr_surf.iter().sum::<f64>() - 1.).abs() > 1e-6
            || s.z0m_in <= 0.
            || s.zdm_in < 0.
            || s.z <= s.zdm_in + s.z0m_in
        {
            return Err("invalid fractions, forcing height, roughness or displacement".into());
        }
        let p = &cfg.config;
        if p.net_radiation_method != 1
            || p.storage_heat_method != 1
            || p.emissions_method != 2
            || p.rough_len_mom_method != 1
            || p.snow_use != 0
            || p.stebbs_method != 0
            || p.smd_method != 0
            || p.water_use_method != 0
            || p.lai_method != 1
            || p.kdown_split_method != 2
        {
            return Err("unsupported physics: use the resolved KCL options with supplied Ldown (make example)".into());
        }
        let site = Arc::new(Self { yaml, hash, cfg });
        *recent()? = Arc::downgrade(&site);
        Ok(site)
    }
}

pub struct Evolution {
    pub last: Stamp,
    pub state: bridge::SuewsState,
    pub timer: bridge::SuewsTimer,
}

pub struct Column {
    pub site: Arc<Site>,
    pub evolution: Option<Evolution>,
}

impl Column {
    pub fn new(path: &Path, grid: i32, dt: i32) -> Result<Self> {
        if dt != DT {
            return Err("expected dt_seconds=300".into());
        }
        Ok(Self {
            site: Site::read(path, grid)?,
            evolution: None,
        })
    }

    pub fn step(&mut self, f: Forcing) -> Result<Flux> {
        let (flux, next) = self.propose(f)?;
        self.evolution = Some(next);
        Ok(flux)
    }

    pub fn propose(&self, f: Forcing) -> Result<(Flux, Evolution)> {
        let last = [f.year, f.doy, f.hour, f.minute];
        let end = minutes(last)?;
        let block = f.block(last)?;
        let (output, state, timer, warnings) = if let Some(prev) = &self.evolution {
            if end != minutes(prev.last)? + i64::from(DT / 60) {
                return Err(format!(
                    "expected next 300 s interval after {:?}",
                    prev.last
                ));
            }
            prev.timer
                .dt_since_start
                .checked_add(DT)
                .ok_or("SUEWS elapsed time overflow")?;
            let cfg = &self.site.cfg;
            // Native continuation. The kernel reads its calendar from the
            // forcing row. Keep a rollback copy until all outputs pass.
            let run = bridge::run_simulation(bridge::SimulationInput {
                timer: prev.timer.clone(),
                config: cfg.config.clone(),
                site: cfg.site.clone(),
                site_scalars: cfg.site_scalars.clone(),
                state: prev.state.clone(),
                forcing_block: block,
                len_sim: 1,
                nlayer: cfg.nlayer,
                ndepth: cfg.ndepth,
            })
            .map_err(|e| e.to_string())?;
            (run.output_block, run.state, run.timer, run.warnings)
        } else {
            // Delegate all cold-start rules to the same entry point as SuPy.
            let (out, state, timer, _, warnings) =
                bridge::run_from_config_str_and_forcing(&self.site.yaml, block, 1)
                    .map_err(|e| e.to_string())?;
            (out, state, timer, warnings)
        };
        if warnings.total != 0 {
            return Err(format!(
                "SUEWS reported {} warnings: {:?}",
                warnings.total,
                warnings.entries.first()
            ));
        }
        let flux = Flux::decode(&output)?;
        Ok((flux, Evolution { last, state, timer }))
    }
}
