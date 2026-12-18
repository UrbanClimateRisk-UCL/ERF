//! C boundary for one independent SUEWS column per opaque handle.
//! The caller owns all string and struct storage for the duration of a call.
mod column;
mod restart;

use column::{Column, Flux, Forcing};
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::collections::HashMap;
use std::ffi::{c_char, c_int, c_void, CStr};
use std::mem::{size_of, MaybeUninit};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;
use std::ptr;
use std::sync::{Arc, LazyLock, Mutex};

type Result<T> = std::result::Result<T, String>;
type Handle = *mut c_void;

// A handle is a never-recycled token, never a dereferenceable Rust pointer.
// Removing it cannot free a column while another call still has a reference.
#[derive(Default)]
struct Registry {
    last: usize,
    live: HashMap<usize, Arc<Mutex<Column>>>,
}

static COLUMNS: LazyLock<Mutex<Registry>> = LazyLock::new(Default::default);

// Keep the Fortran stack off potentially small host threads. One worker per
// process also avoids silently starting a machine-wide pool on every MPI rank.
static WORKER: LazyLock<Result<ThreadPool>> = LazyLock::new(|| {
    ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(suews_bridge::FORTRAN_WORKER_STACK_SIZE)
        .build()
        .map_err(|e| e.to_string())
});

fn worker<T: Send>(f: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    WORKER.as_ref().map_err(Clone::clone)?.install(f)
}

fn with_column<T: Send>(ctx: Handle, f: impl FnOnce(&mut Column) -> Result<T> + Send) -> Result<T> {
    let column = COLUMNS
        .lock()
        .map_err(|_| "registry poisoned")?
        .live
        .get(&(ctx as usize))
        .cloned()
        .ok_or("unknown or destroyed SUEWS handle")?;
    worker(move || {
        let mut c = column.lock().map_err(|_| "column poisoned, recreate it")?;
        f(&mut c)
    })
}

unsafe fn path(p: *const c_char) -> Result<PathBuf> {
    if p.is_null() {
        return Err("null path".into());
    }
    let s = unsafe { CStr::from_ptr(p) }
        .to_str()
        .map_err(|_| "expected UTF-8 path")?;
    if s.is_empty() {
        return Err("empty path".into());
    }
    Ok(s.into())
}

// SAFETY: where provided, err must point to cap writable bytes.
unsafe fn boundary<T>(err: *mut c_char, cap: usize, fail: T, f: impl FnOnce() -> Result<T>) -> T {
    let result = catch_unwind(AssertUnwindSafe(f));
    let msg = match &result {
        Ok(Ok(_)) => "",
        Ok(Err(e)) => e.as_str(),
        Err(_) => "panic in SUEWS adapter",
    };
    if !err.is_null() && cap > 0 {
        let mut n = msg.len().min(cap - 1);
        while !msg.is_char_boundary(n) {
            n -= 1;
        }
        unsafe {
            ptr::copy_nonoverlapping(msg.as_ptr(), err.cast(), n);
            err.add(n).write(0);
        }
    }
    match result {
        Ok(Ok(ok)) => ok,
        _ => fail,
    }
}

#[no_mangle]
unsafe extern "C" fn erf_suews_create(
    yaml_path: *const c_char,
    grid_id: c_int,
    dt_seconds: c_int,
    err: *mut c_char,
    cap: usize,
) -> Handle {
    unsafe {
        boundary(err, cap, ptr::null_mut(), || {
            let yaml = path(yaml_path)?;
            let column = worker(|| Column::new(&yaml, grid_id, dt_seconds))?;
            let mut registry = COLUMNS.lock().map_err(|_| "registry poisoned")?;
            let id = registry
                .last
                .checked_add(1)
                .ok_or("SUEWS handle space exhausted")?;
            registry.last = id;
            registry.live.insert(id, Arc::new(Mutex::new(column)));
            Ok(id as Handle)
        })
    }
}

#[repr(C)]
struct Metadata {
    height_m: f64,
    utc_offset_hours: f64,
}

#[no_mangle]
extern "C" fn erf_suews_abi_version() -> c_int {
    1
}

#[no_mangle]
unsafe extern "C" fn erf_suews_metadata(
    ctx: Handle,
    output: *mut Metadata,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    unsafe {
        boundary(err, cap, 1, || {
            if output.is_null() || !output.is_aligned() {
                return Err("null or misaligned metadata pointer".into());
            }
            let meta = with_column(ctx, |c| {
                let site = &c.site.cfg.site_scalars;
                Ok(Metadata {
                    height_m: site.z,
                    utc_offset_hours: site.timezone,
                })
            })?;
            output.write(meta);
            Ok(0)
        })
    }
}

#[no_mangle]
unsafe extern "C" fn erf_suews_step(
    ctx: Handle,
    input: *const Forcing,
    output: *mut Flux,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    unsafe {
        boundary(err, cap, 1, || {
            if input.is_null() || output.is_null() || !input.is_aligned() || !output.is_aligned() {
                return Err("null or misaligned forcing or flux pointer".into());
            }
            let row = input.read();
            let flux = with_column(ctx, |c| c.step(row))?;
            output.write(flux);
            Ok(0)
        })
    }
}

// Resolve every token before issuing one work item to the stack-sized
// thread. A batch changes the dispatch granularity, never the physics or
// the concurrency of the Fortran calls. The successful prefix is committed.
#[no_mangle]
unsafe extern "C" fn erf_suews_step_batch(
    count: usize,
    handles: *const Handle,
    input: *const Forcing,
    output: *mut Flux,
    failed: *mut usize,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    // SAFETY: the caller supplies three disjoint contiguous arrays of count
    // entries and writable, non-overlapping failed and error storage.
    unsafe {
        boundary(err, cap, 1, || {
            if failed.is_null() || !failed.is_aligned() {
                return Err("missing or misaligned batch error index".into());
            }
            failed.write(count);
            if count == 0 {
                return Ok(0);
            }
            let width = size_of::<Flux>()
                .max(size_of::<Forcing>())
                .max(size_of::<Handle>());
            if count > isize::MAX as usize / width
                || handles.is_null()
                || input.is_null()
                || output.is_null()
                || !handles.is_aligned()
                || !input.is_aligned()
                || !output.is_aligned()
            {
                return Err("invalid SUEWS batch size or array".into());
            }
            let index = &mut *failed;
            let mut columns = Vec::with_capacity(count);
            {
                let registry = COLUMNS.lock().map_err(|_| "registry poisoned")?;
                let mut seen = std::collections::HashSet::with_capacity(count);
                for (i, &handle) in std::slice::from_raw_parts(handles, count)
                    .iter()
                    .enumerate()
                {
                    let id = handle as usize;
                    *index = i;
                    if !seen.insert(id) {
                        return Err("duplicate SUEWS handle in batch".into());
                    }
                    columns.push(
                        registry
                            .live
                            .get(&id)
                            .cloned()
                            .ok_or("unknown or destroyed SUEWS handle")?,
                    );
                }
            }
            let rows = std::slice::from_raw_parts(input, count);
            // Callers may pass uninitialised output storage.
            let fluxes = std::slice::from_raw_parts_mut(output.cast::<MaybeUninit<Flux>>(), count);
            *index = count;
            worker(move || {
                for (i, column) in columns.iter().enumerate() {
                    *index = i;
                    let mut c = column.lock().map_err(|_| "column poisoned, recreate it")?;
                    fluxes[i].write(c.step(rows[i])?);
                }
                *index = count;
                Ok(0)
            })
        })
    }
}

#[no_mangle]
unsafe extern "C" fn erf_suews_save(
    ctx: Handle,
    file: *const c_char,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    unsafe {
        boundary(err, cap, 1, || {
            let file = path(file)?;
            with_column(ctx, |c| c.save(&file))?;
            Ok(0)
        })
    }
}

#[no_mangle]
unsafe extern "C" fn erf_suews_load(
    ctx: Handle,
    file: *const c_char,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    unsafe {
        boundary(err, cap, 1, || {
            let file = path(file)?;
            with_column(ctx, |c| c.load(&file))?;
            Ok(0)
        })
    }
}

#[no_mangle]
extern "C" fn erf_suews_destroy(ctx: Handle) {
    let _ = catch_unwind(|| {
        if let Ok(mut registry) = COLUMNS.lock() {
            registry.live.remove(&(ctx as usize));
        }
    });
}
