# Benchmark machine

All timings in [PERFORMANCE.md](PERFORMANCE.md) and [COMPARISON.md](COMPARISON.md), and the public benchmark sets in [bench/public/](bench/public/), were measured on one machine. `bench/hwinfo.sh` prints these facts. Each timing stage runs it and keeps the output with its times.

Recorded 2026-11-30:

| | |
|---|---|
| Machine | Lenovo ThinkPad T14s Gen 6 (laptop) |
| CPU | AMD Ryzen AI 7 PRO 360: 8 cores, 2 threads each, so 16 logical CPUs; 1 socket, 1 NUMA node |
| Core types | Hybrid. 6 logical CPUs reach 5.09 GHz, 10 reach 3.32 GHz (Zen 5 and Zen 5c cores) |
| Caches | L1d 48 KiB per core, L2 1 MiB per core, L3 16 MiB in 2 slices of 8 MiB |
| SIMD | AVX2, AVX-512 (F, BW) |
| RAM | 61.9 GiB usable to the OS, plus 32 GiB swap. Memory type and speed are not recorded: reading them needs root |
| Disk | Micron MTFDKBA1T0TGD NVMe SSD, 1 TB, ext4. Benchmark data lives in `/var/tmp`, not on the encrypted home (see PERFORMANCE.md) |
| OS | Linux Mint 22.3, kernel 7.0.0-43, glibc 2.39 |
| CPU frequency | amd-pstate (active), governor `powersave`, EPP `balance_performance`, boost on, platform profile `balanced`, on AC power |
| Transparent huge pages | `madvise` |
| Rust | rustc 1.99.0. Rust tools were built with `-C target-cpu=native` |

## What this means for the timings

- **Laptop, not a server.** Clocks follow temperature and the power profile. Long multi-threaded runs can slow as the chassis heats up. Each timed run is repeated 3 times and the median is reported, which reduces this effect but does not remove it.
- **Hybrid cores.** The scheduler places threads on the fast cores first. One thread runs at up to 5.09 GHz. At 16 threads, most threads run on the 3.32 GHz cores, and the two threads of each core share it. Scaling from 1 to 16 threads is therefore below linear for every tool, and the numbers would differ on a server with uniform cores.
- **"16 threads" means 8 physical cores.** Earlier text in PERFORMANCE.md and COMPARISON.md said "16 cores"; that has been corrected.
- **Memory-bound lookups.** bycatch and Kraken2-style tools spend most of their scan time on random index lookups, so memory latency and the TLB matter more than clock speed (PERFORMANCE.md, "Where scan time goes").
- **Earlier runs.** The fair benchmark (2026-11-24/25) and the head-to-head runs (2026-11-21/23) used this same machine. Its frequency and power settings were not recorded at the time. They are the system defaults, and no change to them is known.
