//! Writes a stress field straight to a gzip-compressed CSV file, in the layout `fitting.match_stresses` saves with
//! `save_stress_field=True`.
//!
//! A field has 360 rows per location, so the file for a 9000-point curve has 3.2 million rows. The locations are
//! formatted and compressed in blocks on the rayon thread pool; each block is its own gzip member, and a file of
//! concatenated members is a valid gzip file that reads back as one stream.
//!
//! A file that stops at the end of a member is still a valid gzip file, so one that was cut short would read back as
//! a smaller field without any error. The file is therefore written under a temporary name and only takes its real
//! name once it is complete.

use std::fmt;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;

use crate::stress::{field_order, round_heading, FieldParams, FieldSeries, Interior, StressError};

pub const HEADER: &str = "lon,lat,stress,heading,headingCategory,deltaStress,time,overallMaxStress,stressPctOfMax\n";

/// Locations per gzip member: 32 locations are 11520 rows, about 1.5 MB of text.
const LOCATIONS_PER_BLOCK: usize = 32;

#[derive(Debug)]
pub enum FieldFileError {
    Stress(StressError),
    Io(io::Error),
    /// The caller asked for the write to stop
    Interrupted,
}

impl fmt::Display for FieldFileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FieldFileError::Stress(error) => error.fmt(f),
            FieldFileError::Io(error) => error.fmt(f),
            FieldFileError::Interrupted => f.write_str("interrupted"),
        }
    }
}

impl std::error::Error for FieldFileError {}

impl From<StressError> for FieldFileError {
    fn from(error: StressError) -> Self {
        FieldFileError::Stress(error)
    }
}

impl From<io::Error> for FieldFileError {
    fn from(error: io::Error) -> Self {
        FieldFileError::Io(error)
    }
}

/// Appends a float as the shortest text that reads back as the same value. NaN is written as an empty field and
/// infinities as `inf` and `-inf`, as pandas does.
fn push_float(text: &mut Vec<u8>, buffer: &mut ryu::Buffer, value: f64) {
    if value.is_nan() {
        return;
    }
    if value.is_infinite() {
        text.extend_from_slice(if value > 0.0 { b"inf" } else { b"-inf" });
        return;
    }
    text.extend_from_slice(buffer.format_finite(value).as_bytes());
}

fn push_integer(text: &mut Vec<u8>, value: i64) {
    let mut digits = [0u8; 20];
    let mut position = digits.len();
    let mut rest = value.unsigned_abs();
    loop {
        position -= 1;
        digits[position] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }

    if value < 0 {
        text.push(b'-');
    }
    text.extend_from_slice(&digits[position..]);
}

/// Appends a whole-valued float as an integer; anything else is written as a float.
fn push_whole(text: &mut Vec<u8>, buffer: &mut ryu::Buffer, value: f64) {
    if value.fract() == 0.0 && value.abs() < 9.0e15 {
        push_integer(text, value as i64);
    } else {
        push_float(text, buffer, value);
    }
}

/// The CSV rows of a block of locations.
fn block_text(
    series: &FieldSeries,
    lon: &[f64],
    lat: &[f64],
    points: &[usize],
    tolerance: f64,
) -> Result<Vec<u8>, StressError> {
    let steps = series.steps();
    let mut stress = vec![0.0; steps];
    let mut heading = vec![0.0; steps];
    let mut buffer = ryu::Buffer::new();
    let mut location = Vec::with_capacity(48);
    let mut overall_max = Vec::with_capacity(24);
    let mut text = Vec::with_capacity(points.len() * steps * 136);

    for &point in points {
        series.fill(lon[point], lat[point], &mut stress, &mut heading)?;
        let max = stress.iter().copied().fold(f64::NEG_INFINITY, f64::max);

        location.clear();
        push_float(&mut location, &mut buffer, lon[point]);
        location.push(b',');
        push_float(&mut location, &mut buffer, lat[point]);
        location.push(b',');

        overall_max.clear();
        push_float(&mut overall_max, &mut buffer, max);
        overall_max.push(b',');

        for step in 0..steps {
            let previous = if step == 0 { steps - 1 } else { step - 1 };

            text.extend_from_slice(&location);
            push_float(&mut text, &mut buffer, stress[step]);
            text.push(b',');
            push_float(&mut text, &mut buffer, heading[step]);
            text.push(b',');
            push_whole(&mut text, &mut buffer, round_heading(heading[step], tolerance));
            text.push(b',');
            push_float(&mut text, &mut buffer, stress[step] - stress[previous]);
            text.push(b',');
            push_integer(&mut text, step as i64);
            text.push(b',');
            text.extend_from_slice(&overall_max);
            push_float(&mut text, &mut buffer, stress[step] / max);
            text.push(b'\n');
        }
    }

    Ok(text)
}

/// Compresses text into one gzip member.
fn gzip_member(text: &[u8]) -> io::Result<Vec<u8>> {
    let mut encoder = GzEncoder::new(Vec::with_capacity(text.len() / 3), Compression::default());
    encoder.write_all(text)?;
    encoder.finish()
}

/// A name next to `path` that no other write in this process is using: renaming a file within a folder replaces
/// `path` in one step.
fn temporary_path(path: &Path) -> io::Result<PathBuf> {
    static WRITES: AtomicU64 = AtomicU64::new(0);

    let name = path
        .file_name()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, format!("{} is not a file name", path.display())))?;
    let mut temporary = std::ffi::OsString::from(".");
    temporary.push(name);
    temporary.push(format!(".{}-{}.tmp", std::process::id(), WRITES.fetch_add(1, Ordering::Relaxed)));

    Ok(path.with_file_name(temporary))
}

/// Creates or replaces the file at `path` with what `write` produces. The data goes to a temporary file in the same
/// folder that is renamed to `path` once `write` has succeeded, so `path` never holds part of a file: if `write`
/// fails, whatever was at `path` before is still there.
fn replace_file<E: From<io::Error>>(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<File>) -> Result<(), E>,
) -> Result<(), E> {
    let temporary = temporary_path(path)?;
    let mut file = BufWriter::new(File::create(&temporary)?);

    let written = write(&mut file)
        .and_then(|()| file.into_inner().map(drop).map_err(|error| E::from(error.into_error())))
        .and_then(|()| fs::rename(&temporary, path).map_err(E::from));

    if written.is_err() {
        // Nothing useful can be done if this fails too; the error that matters is the one from the write
        let _ = fs::remove_file(&temporary);
    }

    written
}

/// Writes the stress field of the given locations over one orbit to `path` as a gzip-compressed CSV.
///
/// The rows are those of [`crate::stress::stress_field`] (sorted by latitude, longitude and time step) with two more
/// columns: the largest stress the location reaches over the orbit and the row's stress as a fraction of it.
pub fn write_stress_field(
    path: &Path,
    interior: &Interior,
    lon: &[f64],
    lat: &[f64],
    params: &FieldParams,
    tolerance: f64,
) -> Result<(), FieldFileError> {
    write_stress_field_unless(path, interior, lon, lat, params, tolerance, &|| false)
}

/// [`write_stress_field`] that can be stopped: `interrupted` is asked before each wave of blocks, and a write it
/// answers `true` to ends with [`FieldFileError::Interrupted`], leaving `path` as it was.
pub fn write_stress_field_unless(
    path: &Path,
    interior: &Interior,
    lon: &[f64],
    lat: &[f64],
    params: &FieldParams,
    tolerance: f64,
    interrupted: &dyn Fn() -> bool,
) -> Result<(), FieldFileError> {
    assert_eq!(lon.len(), lat.len(), "lon and lat must have the same length");

    let series = FieldSeries::new(interior, params)?;
    let order = field_order(lon, lat);

    replace_file(path, |file| {
        file.write_all(&gzip_member(HEADER.as_bytes())?)?;

        // Blocks are compressed a wave at a time so that only a wave of finished blocks is held in memory
        let wave = LOCATIONS_PER_BLOCK * rayon::current_num_threads().max(1) * 2;
        for locations in order.chunks(wave) {
            if interrupted() {
                return Err(FieldFileError::Interrupted);
            }

            let members: Vec<Vec<u8>> = locations
                .par_chunks(LOCATIONS_PER_BLOCK)
                .map(|points| -> Result<Vec<u8>, FieldFileError> {
                    Ok(gzip_member(&block_text(&series, lon, lat, points, tolerance)?)?)
                })
                .collect::<Result<_, _>>()?;

            for member in members {
                file.write_all(&member)?;
            }
        }

        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stress::stress_field;
    use crate::stress::tests::interior1;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;
    use std::path::PathBuf;

    fn params() -> FieldParams {
        FieldParams { phase_deg: 144.0, eccentricity: 0.01, obliquity_rad: 0.7f64.to_radians(), nsr_rad: 0.0, steps: 360 }
    }

    fn scratch_file(name: &str) -> PathBuf {
        let folder = std::env::temp_dir().join(format!("cycloid_core_fieldfile_{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        folder.join(name)
    }

    /// An empty folder of its own for a test that looks at what a write leaves behind.
    fn scratch_folder(name: &str) -> PathBuf {
        let folder = scratch_file(name);
        let _ = std::fs::remove_dir_all(&folder);
        std::fs::create_dir_all(&folder).unwrap();
        folder
    }

    fn files_in(folder: &Path) -> Vec<String> {
        let mut names: Vec<String> = std::fs::read_dir(folder)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        names.sort();
        names
    }

    fn read_lines(path: &Path) -> Vec<String> {
        let mut text = String::new();
        MultiGzDecoder::new(File::open(path).unwrap()).read_to_string(&mut text).unwrap();
        text.lines().map(str::to_owned).collect()
    }

    fn text_of(write: impl Fn(&mut Vec<u8>, &mut ryu::Buffer)) -> String {
        let mut text = Vec::new();
        write(&mut text, &mut ryu::Buffer::new());
        String::from_utf8(text).unwrap()
    }

    #[test]
    fn floats_read_back_as_the_same_value() {
        for value in [0.1, -203.58000000000004, 1.0e-7, 6.02e23, 0.0, 5.0, f64::MIN_POSITIVE, 1.0 / 3.0] {
            let text = text_of(|text, buffer| push_float(text, buffer, value));
            assert_eq!(text.parse::<f64>().unwrap(), value, "{text}");
        }
    }

    #[test]
    fn missing_and_infinite_values_are_written_like_pandas() {
        assert_eq!(text_of(|text, buffer| push_float(text, buffer, f64::NAN)), "");
        assert_eq!(text_of(|text, buffer| push_float(text, buffer, f64::INFINITY)), "inf");
        assert_eq!(text_of(|text, buffer| push_float(text, buffer, f64::NEG_INFINITY)), "-inf");
        assert_eq!(text_of(|text, buffer| push_whole(text, buffer, f64::NAN)), "");
    }

    #[test]
    fn whole_values_are_written_as_integers() {
        assert_eq!(text_of(|text, buffer| push_whole(text, buffer, 359.0)), "359");
        assert_eq!(text_of(|text, buffer| push_whole(text, buffer, -12.0)), "-12");
        assert_eq!(text_of(|text, buffer| push_whole(text, buffer, 0.0)), "0");
        assert_eq!(text_of(|text, buffer| push_whole(text, buffer, 12.5)), "12.5");
        assert_eq!(text_of(|text, _| push_integer(text, i64::MIN)), "-9223372036854775808");
        assert_eq!(text_of(|text, _| push_integer(text, 1_000_007)), "1000007");
    }

    #[test]
    fn file_holds_the_rows_of_the_stress_field() {
        // 100 locations: several blocks, in an order that differs from the sorted order of the file
        let lon: Vec<f64> = (0..100).map(|point| 200.0 + ((point * 37) % 100) as f64 * 0.31).collect();
        let lat: Vec<f64> = (0..100).map(|point| -60.0 + ((point * 53) % 100) as f64 * 0.17).collect();
        let (interior, params) = (interior1(), params());
        let path = scratch_file("field.csv.gz");

        write_stress_field(&path, &interior, &lon, &lat, &params, 1.0).unwrap();

        let lines = read_lines(&path);
        let field = stress_field(&interior, &lon, &lat, &params, 1.0).unwrap();
        assert_eq!(lines[0], HEADER.trim_end());
        assert_eq!(lines.len(), 100 * 360 + 1);

        for (row, line) in lines[1..].iter().enumerate() {
            let fields: Vec<&str> = line.split(',').collect();
            assert_eq!(fields.len(), 9);

            let value = |column: usize| fields[column].parse::<f64>().unwrap();
            assert_eq!(value(0), field.lon[row]);
            assert_eq!(value(1), field.lat[row]);
            assert_eq!(value(2), field.stress[row]);
            assert_eq!(value(3), field.heading[row]);
            assert_eq!(fields[4].parse::<i64>().unwrap() as f64, field.heading_category[row]);
            assert_eq!(value(5), field.delta_stress[row]);
            assert_eq!(fields[6].parse::<i64>().unwrap(), field.time[row]);

            let location = row - row % 360;
            let max = field.stress[location..location + 360].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            assert_eq!(value(7), max);
            assert_eq!(value(8), field.stress[row] / max);
        }
    }

    #[test]
    fn a_field_without_locations_is_just_the_header() {
        let path = scratch_file("empty.csv.gz");
        write_stress_field(&path, &interior1(), &[], &[], &params(), 1.0).unwrap();
        assert_eq!(read_lines(&path), vec![HEADER.trim_end().to_owned()]);
    }

    #[test]
    fn an_existing_file_is_replaced() {
        let path = scratch_file("replaced.csv.gz");
        std::fs::write(&path, vec![b'x'; 100_000]).unwrap();
        write_stress_field(&path, &interior1(), &[203.0], &[-60.0], &params(), 1.0).unwrap();
        assert_eq!(read_lines(&path).len(), 361);
    }

    #[test]
    fn a_missing_folder_is_an_io_error() {
        let path = scratch_file("no_such_folder").join("field.csv.gz");
        let error = write_stress_field(&path, &interior1(), &[203.0], &[-60.0], &params(), 1.0).unwrap_err();
        assert!(matches!(error, FieldFileError::Io(ref error) if error.kind() == io::ErrorKind::NotFound));
    }

    #[test]
    fn stress_errors_are_reported_before_the_file_is_created() {
        let mut interior = interior1();
        interior.modal_strengths.push(1.0);
        let path = scratch_file("never_created.csv.gz");

        let error = write_stress_field(&path, &interior, &[203.0], &[-60.0], &params(), 1.0).unwrap_err();

        assert!(matches!(error, FieldFileError::Stress(_)));
        assert!(!path.exists());
    }
    #[test]
    fn a_write_that_fails_leaves_the_existing_file_alone() {
        let folder = scratch_folder("failed_write");
        let path = folder.join("field.csv.gz");
        std::fs::write(&path, b"earlier contents").unwrap();

        let result: Result<(), io::Error> = replace_file(&path, |file| {
            file.write_all(&[b'x'; 100_000])?;
            Err(io::Error::other("disk full"))
        });

        assert_eq!(result.unwrap_err().to_string(), "disk full");
        assert_eq!(std::fs::read(&path).unwrap(), b"earlier contents");
        assert_eq!(files_in(&folder), ["field.csv.gz"]);
    }

    #[test]
    fn a_write_that_fails_does_not_create_the_file() {
        let folder = scratch_folder("failed_first_write");

        let result: Result<(), io::Error> = replace_file(&folder.join("field.csv.gz"), |file| {
            file.write_all(b"half a file")?;
            Err(io::Error::other("disk full"))
        });

        assert!(result.is_err());
        assert!(files_in(&folder).is_empty());
    }

    #[test]
    fn only_the_finished_file_is_left_in_the_folder() {
        let folder = scratch_folder("finished_write");
        let path = folder.join("field.csv.gz");

        write_stress_field(&path, &interior1(), &[203.0, 204.0], &[-60.0, -59.0], &params(), 1.0).unwrap();

        assert_eq!(files_in(&folder), ["field.csv.gz"]);
        assert_eq!(read_lines(&path).len(), 2 * 360 + 1);
    }

    #[test]
    fn a_file_name_without_a_folder_is_written_to_the_working_directory() {
        assert_eq!(temporary_path(Path::new("field.csv.gz")).unwrap().parent(), Some(Path::new("")));
        assert_eq!(
            temporary_path(Path::new("output/run/field.csv.gz")).unwrap().parent(),
            Some(Path::new("output/run"))
        );
        assert_ne!(
            temporary_path(Path::new("field.csv.gz")).unwrap(),
            temporary_path(Path::new("field.csv.gz")).unwrap()
        );
        assert!(temporary_path(Path::new("output/..")).is_err());
    }

    #[test]
    fn an_interrupted_write_leaves_the_folder_as_it_was() {
        let folder = scratch_folder("interrupted_write");
        let path = folder.join("field.csv.gz");
        std::fs::write(&path, b"earlier contents").unwrap();
        let lon: Vec<f64> = (0..100).map(|point| 200.0 + point as f64 * 0.3).collect();
        let lat = vec![-60.0; 100];

        let error =
            write_stress_field_unless(&path, &interior1(), &lon, &lat, &params(), 1.0, &|| true).unwrap_err();

        assert!(matches!(error, FieldFileError::Interrupted));
        assert_eq!(std::fs::read(&path).unwrap(), b"earlier contents");
        assert_eq!(files_in(&folder), ["field.csv.gz"]);
    }

    #[test]
    fn a_location_whose_stress_is_not_a_number_leaves_no_file() {
        let folder = scratch_folder("not_a_number");
        let path = folder.join("field.csv.gz");

        let error =
            write_stress_field(&path, &interior1(), &[203.0, f64::NAN], &[-60.0, -59.0], &params(), 1.0).unwrap_err();

        assert!(matches!(error, FieldFileError::Stress(StressError::NotANumber { .. })));
        assert!(files_in(&folder).is_empty());
    }
}
