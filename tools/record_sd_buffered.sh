#!/bin/bash
# Record DUR s at 8 Msps (8-bit I/Q) straight to the SD card through a 3-GB RAM buffer (tools/bufwrite.py),
# then check: exact size, every 2-s window at full rate, no "Couldn't transfer" abort, buffer never full.
# usage: tools/record_sd_buffered.sh [DUR s, default 1800]
set -u
ROOT="/home/jitusanwale/Desktop/NavIC L1"
LOCAL="$ROOT/captures"
DUR=${1:-1800}; FS=8000000
NAME="sky_L1_8M_${DUR}s_$(date +%Y%m%d_%H%M)"
LOG="$LOCAL/$NAME.log"; NEED=$((FS*DUR*2))
FREE=$(df --output=avail -B1 "$LOCAL" | tail -1)
if [ "$FREE" -lt $((NEED + 10000000000)) ]; then echo "not enough space on the SD card"; exit 2; fi
echo "== $(date -Is) recording $DUR s to $LOCAL/$NAME.cs8 via 3-GB RAM buffer" | tee "$LOG"
START=$(date -Is)
hackrf_transfer -f 1575420000 -s $FS -b 7000000 -a 1 -l 32 -g 30 -n $((FS*DUR)) -r - 2> "$LOCAL/$NAME.transfer.log" \
    | python3 "$ROOT/tools/bufwrite.py" "$LOCAL/$NAME.cs8" 3000 2> "$LOCAL/$NAME.buffer.log"
END=$(date -Is)
sync
SZ=$(stat -c %s "$LOCAL/$NAME.cs8" 2>/dev/null || echo 0)
SHORT=$(grep -E "MiB / [0-9.]+ sec" "$LOCAL/$NAME.transfer.log" | awk 'NR>1 {if ($1/$4 < 15.5) n++} END{print n+0}')
FULL=$(tail -1 "$LOCAL/$NAME.buffer.log" | grep -o "full events [0-9]*" | awk '{print $3}')
PEAK=$(tail -1 "$LOCAL/$NAME.buffer.log" | grep -o "peak buffer [0-9]*" | awk '{print $3}')
echo "recorded $SZ bytes (expected $NEED), readings below 15.5 MiB/s: $SHORT, buffer peak ${PEAK} MiB, full events ${FULL}" | tee -a "$LOG"
if [ "$SZ" -ne "$NEED" ] || [ "$SHORT" -gt 0 ] || [ "${FULL:-1}" -gt 0 ] || grep -q "Couldn't transfer" "$LOCAL/$NAME.transfer.log"; then
    echo "RECORDING FAILED" | tee -a "$LOG"; exit 3
fi
SUM=$(sha256sum "$LOCAL/$NAME.cs8" | cut -d' ' -f1)
echo "$SUM  $NAME.cs8" > "$LOCAL/$NAME.sha256"
cat > "$LOCAL/$NAME.txt" <<META
NavIC L1 / GPS L1 sky recording
file:        $NAME.cs8
format:      complex int8 (I,Q interleaved), 8.000 Msps, centre 1575.420 MHz (IF 0)
front end:   HackRF One r7, 7-MHz baseband filter, RF amp on, LNA 32 dB, VGA 30 dB, antenna power off
antenna:     rooftop multi-band active antenna, 25 m HLF-400, bias-T + inline LNA (as in the paper)
reference:   20.108493703 N, 73.953308936 E, 532.373 m (ITRF2020, epoch 2026.930, CSRS-PPP)
start (host clock): $START
end   (host clock): $END
duration:    $DUR s, size $SZ bytes, readings below full rate: $SHORT, RAM buffer peak $PEAK MiB
sha256:      $SUM
replay:      l1_rx --file $NAME.cs8 --fs 8e6
META
echo "RECORDING OK - $(date -Is)" | tee -a "$LOG"
