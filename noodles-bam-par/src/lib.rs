//! **noodles-bam-par** provides high-throughput parallel BGZF block parsing, zero-copy
//! [`RecordRef`](noodles_bam::RecordRef) streaming, 32-byte raw header filter pushdown,
//! optional `mmap` I/O, and `.bai`/unindexed chunk scheduling for [`noodles_bam`].

pub mod block_stream;
pub mod ext;
pub mod filter;
pub mod planner;
pub mod reader;
pub mod sync;

#[cfg(test)]
mod tests;

pub use noodles_bam as bam;

pub use self::{
    block_stream::{BlockStream, IoMode},
    ext::RecordRefExt,
    filter::RecordFilter,
    planner::{
        ByteChunk, PlanConfig, RegionTask, TargetRegion, WindowTask, merge_bgzf_chunks,
        plan_regions, plan_whole_file, plan_windows,
    },
    reader::{
        ChunkStream, ParallelReader, ParallelReaderBuilder, RegionRecordStream, WindowRecordStream,
    },
    sync::plan_unindexed_file,
};
