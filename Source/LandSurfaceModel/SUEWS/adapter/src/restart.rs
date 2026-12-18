//! The native checkpoint carries the complete evolved state and elapsed
//! timer. Bind it to the external configuration and the last forcing time.
use crate::column::{minutes, Column, Evolution, Stamp, DT};
use crate::Result;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::io::Write;
use std::path::Path;
use suews_bridge as bridge;

const PIN: &str = env!("ERF_SUEWS_PIN");

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    version: u32,
    suews: String,
    grid_id: i32,
    yaml_sha256: String,
    last: Option<Stamp>,
    checkpoint: Option<serde_json::Value>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    payload: Snapshot,
    sha256: String,
}

impl Snapshot {
    fn digest(&self) -> Result<String> {
        let bytes = serde_json::to_vec(self).map_err(|e| e.to_string())?;
        Ok(format!("{:x}", Sha256::digest(bytes)))
    }
}

impl Column {
    pub fn save(&self, path: &Path) -> Result<()> {
        let (last, checkpoint) = match &self.evolution {
            None => (None, None),
            Some(run) => {
                let json = bridge::suews_checkpoint_to_json(&run.state, &run.timer)
                    .map_err(|e| e.to_string())?;
                (
                    Some(run.last),
                    Some(serde_json::from_str(&json).map_err(|e| e.to_string())?),
                )
            }
        };
        let payload = Snapshot {
            version: 1,
            suews: PIN.into(),
            grid_id: self.site.cfg.site_scalars.gridiv,
            yaml_sha256: self.site.hash.clone(),
            last,
            checkpoint,
        };
        let file = File {
            sha256: payload.digest()?,
            payload,
        };
        let parent = path.parent().ok_or("expected checkpoint filename")?;
        let mut tmp = tempfile::NamedTempFile::new_in(parent).map_err(|e| e.to_string())?;
        let bytes = serde_json::to_vec(&file).map_err(|e| e.to_string())?;
        tmp.write_all(&bytes)
            .and_then(|_| tmp.as_file().sync_all())
            .map_err(|e| e.to_string())?;
        tmp.persist(path).map_err(|e| e.to_string())?;
        Ok(())
    }

    pub fn load(&mut self, path: &Path) -> Result<()> {
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let file: File = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
        let p = file.payload;
        if file.sha256 != p.digest()? {
            return Err("checkpoint checksum mismatch".into());
        }
        if p.version != 1
            || p.suews != PIN
            || p.grid_id != self.site.cfg.site_scalars.gridiv
            || p.yaml_sha256 != self.site.hash
        {
            return Err("checkpoint version, SUEWS pin, grid or YAML mismatch".into());
        }
        self.evolution = match (p.last, p.checkpoint) {
            (None, None) => None,
            (Some(last), Some(value)) => {
                minutes(last)?;
                let json = value.to_string();
                bridge::validate_checkpoint_for_config(&self.site.yaml, &json)
                    .map_err(|e| e.to_string())?;
                let saved = bridge::suews_checkpoint_from_json(&json).map_err(|e| e.to_string())?;
                let elapsed = saved.timer.dt_since_start;
                if elapsed < DT * 2 || elapsed % DT != 0 {
                    return Err("inconsistent elapsed time".into());
                }
                let [iy, id, it, imin] = last;
                let timer = bridge::SuewsTimer {
                    iy,
                    id,
                    it,
                    imin,
                    isec: 0,
                    tstep: DT,
                    tstep_prev: DT,
                    dt_since_start: elapsed,
                };
                Some(Evolution {
                    last,
                    state: saved.state,
                    timer,
                })
            }
            _ => return Err("incomplete checkpoint".into()),
        };
        Ok(())
    }
}
