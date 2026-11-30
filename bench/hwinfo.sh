#!/bin/bash
# Print the benchmark machine's hardware and software as TSV (key, value). No hostname, user,
# serial numbers or paths. Run at the start of every timing stage and keep the output with the times.
set -uo pipefail
kv() { printf '%s\t%s\n' "$1" "$2"; }
r() { cat "$1" 2>/dev/null || echo "n/a"; }
kv date "$(date +%F)"
kv machine "$(r /sys/class/dmi/id/sys_vendor) $(r /sys/class/dmi/id/product_version)"
kv cpu "$(lscpu | sed -n 's/^Model name: *//p')"
kv sockets_cores_threads "$(lscpu | awk -F': *' '/^Socket\(s\)/{s=$2} /^Core\(s\) per socket/{c=$2} /^Thread\(s\) per core/{t=$2} END{print s" x "c" cores x "t" threads"}')"
kv logical_cpus "$(nproc)"
kv max_mhz_per_cpu "$(cat /sys/devices/system/cpu/cpu*/cpufreq/cpuinfo_max_freq 2>/dev/null | sort | uniq -c | awk '{printf "%s%d x %.0f", s, $1, $2/1000; s=", "}')"
kv caches "$(lscpu | awk -F': *' '/^L1d|^L2|^L3/{gsub(/ cache/,"",$1); printf "%s%s %s", s, $1, $2; s="; "}')"
kv simd "$(for f in avx2 avx512f avx512bw; do grep -qw $f /proc/cpuinfo && printf '%s ' $f; done)"
kv numa_nodes "$(lscpu | sed -n 's/^NUMA node(s): *//p')"
kv ram_gib "$(awk '/MemTotal/{printf "%.1f", $2/1048576}' /proc/meminfo)"
kv swap_gib "$(awk '/SwapTotal/{printf "%.1f", $2/1048576}' /proc/meminfo)"
kv thp "$(r /sys/kernel/mm/transparent_hugepage/enabled)"
kv disk "$(lsblk -dno MODEL,SIZE,TRAN "$(df --output=source /var/tmp | tail -1 | sed 's/p\?[0-9]*$//')" 2>/dev/null | xargs)"
kv filesystem "$(df -T /var/tmp | awk 'NR==2{print $2}')"
kv os "$(. /etc/os-release; echo "$PRETTY_NAME"), kernel $(uname -r)"
kv cpufreq "driver $(r /sys/devices/system/cpu/amd_pstate/status), governor $(r /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor), epp $(r /sys/devices/system/cpu/cpu0/cpufreq/energy_performance_preference), boost $(r /sys/devices/system/cpu/cpufreq/boost)"
kv platform_profile "$(r /sys/firmware/acpi/platform_profile)"
kv ac_power "$(cat /sys/class/power_supply/A*/online 2>/dev/null | head -1 || echo n/a)"
kv rustc "$(rustc --version 2>/dev/null || echo n/a)"
kv glibc "$(ldd --version | head -1 | awk '{print $NF}')"
