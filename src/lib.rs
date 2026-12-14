pub mod adapter;
pub mod fastq;
pub mod pipeline;
pub mod trim;

use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
};
use trim::Trim;

pub struct Options {
    pub paired: bool,
    pub threads: usize,
    pub phred: Option<i32>,
    pub quiet: bool,
    pub validate_pairs: bool,
    pub log: Option<PathBuf>,
    pub summary: Option<PathBuf>,
    pub input: Vec<PathBuf>,
    pub output: Vec<PathBuf>,
    pub steps: Vec<Trim>,
}

impl Options {
    pub fn check_distinct_paths(&self) -> Result<(), String> {
        let mut used = BTreeSet::new();
        #[cfg(unix)]
        use std::os::unix::fs::{FileTypeExt, MetadataExt};
        #[cfg(unix)]
        let mut inodes = BTreeSet::new();
        #[cfg(unix)]
        let null_device = std::fs::metadata("/dev/null")
            .ok()
            .filter(|metadata| metadata.file_type().is_char_device())
            .map(|metadata| metadata.rdev());
        let all = self
            .input
            .iter()
            .chain(&self.output)
            .chain(&self.log)
            .chain(&self.summary);
        for (index, path) in all.enumerate() {
            let is_output = index >= self.input.len();
            let full = path
                .canonicalize()
                .or_else(|error| {
                    if error.kind() != std::io::ErrorKind::NotFound {
                        return Err(error);
                    }
                    if path.symlink_metadata().is_ok() {
                        return Err(error);
                    }
                    let parent = path
                        .parent()
                        .filter(|value| !value.as_os_str().is_empty())
                        .unwrap_or(Path::new("."));
                    let basename = path.file_name().ok_or(error)?;
                    Ok(parent.canonicalize()?.join(basename))
                })
                .map_err(|error| format!("{}: {error}", path.display()))?;
            #[cfg(unix)]
            let metadata = full.metadata().ok();
            // Both unpaired outputs can go to the null device.
            #[cfg(unix)]
            if is_output
                && metadata.as_ref().is_some_and(|metadata| {
                    metadata.file_type().is_char_device() && null_device == Some(metadata.rdev())
                })
            {
                continue;
            }
            if !used.insert(full) && is_output {
                return Err(format!(
                    "the path {} is used more than once",
                    path.display()
                ));
            }
            #[cfg(unix)]
            if let Some(metadata) = metadata
                && !inodes.insert((metadata.dev(), metadata.ino()))
                && is_output
            {
                return Err(format!(
                    "the file {} is used more than once",
                    path.display()
                ));
            }
        }
        Ok(())
    }
}
