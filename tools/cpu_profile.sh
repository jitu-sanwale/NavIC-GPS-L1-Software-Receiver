#!/bin/bash
# Run a command, sample its CPU time (utime+stime of all threads, /proc/<pid>/stat) and RSS once a second,
# and print the mean and peak load in % of one core and the peak RSS.
# usage: tools/cpu_profile.sh <label> <command> [args...]
label=$1; shift
TCK=$(getconf CLK_TCK)
"$@" > /dev/null 2>&1 &
pid=$!
t0=$(date +%s.%N); prev=0; prevt=$t0; peak=0; rss=0; n=0
while kill -0 $pid 2>/dev/null; do
    sleep 1
    [ -r /proc/$pid/stat ] || break
    read -r -a s < <(sed 's/^.*) //' /proc/$pid/stat)
    cpu=$(( s[11] + s[12] ))                   # utime + stime (fields 14, 15)
    r=$(awk '/VmRSS/{print $2}' /proc/$pid/status 2>/dev/null)
    now=$(date +%s.%N)
    load=$(echo "($cpu - $prev) / $TCK / ($now - $prevt) * 100" | bc -l)
    [ $n -gt 0 ] && peak=$(echo "if ($load > $peak) $load else $peak" | bc -l)
    [ -n "$r" ] && [ "$r" -gt "$rss" ] && rss=$r
    prev=$cpu; prevt=$now; last=$cpu; n=$((n+1))
done
wait $pid; rc=$?
t1=$(date +%s.%N)
printf "%s: rc %d, wall %.1f s, CPU %.1f s, mean load %.0f %% of one core, peak 1-s load %.0f %%, peak RSS %.0f MB\n" \
    "$label" $rc "$(echo "$t1 - $t0" | bc -l)" "$(echo "$last / $TCK" | bc -l)" \
    "$(echo "$last / $TCK / ($t1 - $t0) * 100" | bc -l)" "$peak" "$(echo "$rss / 1024" | bc -l)"
