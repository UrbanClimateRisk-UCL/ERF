//! C boundary for one independent SUEWS column per opaque handle.
//! The caller owns all string and struct storage for the duration of a call.
mod column;
mod restart;

use column::{Column, Flux, Forcing};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::collections::HashMap;
use std::ffi::{c_char, c_int, c_void, CStr};
use std::mem::{size_of, MaybeUninit};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;
use std::ptr;
use std::sync::{Arc, LazyLock, Mutex, OnceLock};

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

// MPI ranks have separate pools. Use one worker unless the host explicitly
// reserves more cores for the land scheme before creating any handles.
static WORKER: OnceLock<Result<ThreadPool>> = OnceLock::new();

fn pool(workers: usize) -> Result<&'static ThreadPool> {
    WORKER
        .get_or_init(|| {
            ThreadPoolBuilder::new()
                .num_threads(workers)
                .stack_size(suews_bridge::FORTRAN_WORKER_STACK_SIZE)
                .build()
                .map_err(|e| e.to_string())
        })
        .as_ref()
        .map_err(Clone::clone)
}

fn worker<T: Send>(f: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    pool(1)?.install(f)
}

fn with_column<T: Send>(ctx: Handle, f: impl FnOnce(&mut Column) -> Result<T> + Send) -> Result<T> {
    let column = COLUMNS
        .lock()
        .map_err(|_| "registry poisoned")?
        .live
        .get(&(ctx as usize))
        .cloned()
        .ok_or("unknown or destroyed SUEWS handle")?;
    // Wait for a busy handle on the calling thread. Pool threads
    // must never wait on a handle held by a pending batch.
    let mut guard = column.lock().map_err(|_| "column poisoned, recreate it")?;
    let c = &mut *guard;
    worker(move || f(c))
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

// SAFETY: where provided, err must point to cap writable bytes.
#[no_mangle]
unsafe extern "C" fn erf_suews_set_workers(n: c_int, err: *mut c_char, cap: usize) -> c_int {
    unsafe {
        boundary(err, cap, 1, || {
            if n <= 0 {
                return Err("SUEWS worker count must be positive".into());
            }
            let workers = n as usize;
            if workers > 1 {
                let available = std::thread::available_parallelism().map_err(|e| e.to_string())?;
                if workers > available.get() {
                    return Err(format!(
                        "requested {workers} workers but this rank has {available} CPUs available"
                    ));
                }
            }
            if pool(workers)?.current_num_threads() != workers {
                return Err("configure SUEWS workers before the first call on this rank".into());
            }
            Ok(0)
        })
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
    let mut handle = ptr::null_mut();
    let mut failed = 0;
    // Batch creation writes no handles on error.
    unsafe {
        erf_suews_create_batch(
            1,
            &yaml_path,
            &grid_id,
            dt_seconds,
            &mut handle,
            &mut failed,
            err,
            cap,
        );
    }
    handle
}

#[no_mangle]
unsafe extern "C" fn erf_suews_create_batch(
    count: usize,
    paths: *const *const c_char,
    grids: *const c_int,
    dt: c_int,
    handles: *mut Handle,
    failed: *mut usize,
    err: *mut c_char,
    cap: usize,
) -> c_int {
    // SAFETY: arrays of count entries, valid C strings and disjoint output
    // storage are the caller's responsibility. Copy paths before dispatch.
    unsafe {
        boundary(err, cap, 1, || {
            if failed.is_null() || !failed.is_aligned() {
                return Err("missing or misaligned batch error index".into());
            }
            failed.write(count);
            if count == 0 {
                return Ok(0);
            }
            if count > isize::MAX as usize / size_of::<Result<Column>>()
                || paths.is_null()
                || grids.is_null()
                || handles.is_null()
                || !paths.is_aligned()
                || !grids.is_aligned()
                || !handles.is_aligned()
            {
                return Err("invalid SUEWS create batch size or array".into());
            }
            let mut sites = Vec::with_capacity(count);
            for i in 0..count {
                failed.write(i);
                sites.push((path(*paths.add(i))?, *grids.add(i)));
            }
            failed.write(count);
            let results: Vec<_> = worker(|| {
                Ok(sites
                    .par_iter()
                    .map(|(yaml, grid)| {
                        Column::new(yaml, *grid, dt).map(|column| Arc::new(Mutex::new(column)))
                    })
                    .collect())
            })?;
            // Validate in input order before publishing any handle.
            let mut columns = Vec::with_capacity(count);
            for (i, result) in results.into_iter().enumerate() {
                failed.write(i);
                columns.push(result?);
            }
            failed.write(count);
            let mut registry = COLUMNS.lock().map_err(|_| "registry poisoned")?;
            let last = registry
                .last
                .checked_add(count)
                .ok_or("SUEWS handle space exhausted")?;
            registry
                .live
                .try_reserve(count)
                .map_err(|e| e.to_string())?;
            for (i, column) in columns.into_iter().enumerate() {
                let id = registry.last + i + 1;
                registry.live.insert(id, column);
                handles.add(i).write(id as Handle);
            }
            registry.last = last;
            Ok(0)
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

// Prepare immutable updates in parallel and commit them in the original
// order. Bound temporary states by the pool size, including when one rank
// owns a large domain. Only the successful prefix changes on a step error.
fn advance_batch(
    columns: &mut [&mut Column],
    rows: &[Forcing],
    fluxes: &mut [MaybeUninit<Flux>],
    index: &mut usize,
) -> Result<c_int> {
    let n = rayon::current_num_threads();
    if n == 1 {
        for (i, c) in columns.iter_mut().enumerate() {
            *index = i;
            fluxes[i].write(c.step(rows[i])?);
        }
    } else {
        let width = 8 * n;
        let mut updates = Vec::new();
        for first in (0..columns.len()).step_by(width) {
            let last = (first + width).min(columns.len());
            columns[first..last]
                .par_iter()
                .zip(&rows[first..last])
                .map(|(c, f)| c.propose(*f))
                .collect_into_vec(&mut updates);
            for (i, update) in (first..last).zip(updates.drain(..)) {
                *index = i;
                let (flux, next) = update?;
                columns[i].evolution = Some(next);
                fluxes[i].write(flux);
            }
        }
    }
    *index = columns.len();
    Ok(0)
}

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
            // Never wait for a second lock while holding another. The
            // caller must not submit overlapping batches of handles.
            let mut guards = columns
                .iter()
                .map(|c| c.try_lock().map_err(|_| "column busy or poisoned"))
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let mut targets: Vec<&mut Column> = guards.iter_mut().map(|c| &mut **c).collect();
            worker(move || advance_batch(&mut targets, rows, fluxes, index))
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
