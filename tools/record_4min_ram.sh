#!/bin/bash
# Record a 240-s NavIC L1 / GPS L1 dataset (8 Msps, 8-bit I/Q, cs8) into RAM (/tmp tmpfs), check that every
# second arrived at full rate, then move it to the SD card and verify the move by re-reading.
# The SD card cannot sustain 16 MB/s for minutes (2026-12-17: HackRF aborted at 315 s), so never record to it directly.
set -u
ROOT="/home/jitusanwale/Desktop/NavIC L1"
LOCAL="$ROOT/captures"
STAMP=$(date +%Y%m%d_%H%M)
NAME="sky_L1_8M_240s_$STAMP"
RAM="/tmp/$NAME.cs8"
LOG="$LOCAL/$NAME.log"
FS=8000000; DUR=240
NEED=$((FS*DUR*2))
FREE=$(df --output=avail -B1 /tmp | tail -1)
if [ "$FREE" -lt $((NEED + 100000000)) ]; then echo "not enough RAM in /tmp ($FREE bytes free, need $NEED)"; exit 2; fi
while pgrep -f "l1_rx --live" >/dev/null; do sleep 20; done
echo "== $(date -Is) recording $DUR s to $RAM" | tee "$LOG"
START=$(date -Is)
hackrf_transfer -f 1575420000 -s $FS -b 7000000 -a 1 -l 32 -g 30 -n $((FS*DUR)) -r "$RAM" > "$LOCAL/$NAME.transfer.log" 2>&1
END=$(date -Is)
SZ=$(stat -c %s "$RAM" 2>/dev/null || echo 0)
# every readout after the first: MiB / its own duration must be >= 15.5 MiB/s
SHORT=$(grep -E "MiB / [0-9.]+ sec" "$LOCAL/$NAME.transfer.log" | awk 'NR>1 {if ($1/$4 < 15.5) n++} END{print n+0}')
echo "recorded $SZ bytes (expected $NEED), readings below 15.5 MiB/s: $SHORT" | tee -a "$LOG"
if [ "$SZ" -ne "$NEED" ] || [ "$SHORT" -gt 0 ] || grep -q "Couldn't transfer" "$LOCAL/$NAME.transfer.log"; then
    echo "RECORDING FAILED - left in $RAM for inspection, not moved" | tee -a "$LOG"; exit 3
fi
SUM1=$(sha256sum "$RAM" | cut -d' ' -f1)
echo "== $(date -Is) moving to $LOCAL" | tee -a "$LOG"
cp "$RAM" "$LOCAL/$NAME.cs8" && sync
SUM2=$(sha256sum "$LOCAL/$NAME.cs8" | cut -d' ' -f1)
echo "sha256 RAM $SUM1" | tee -a "$LOG"; echo "sha256 SD  $SUM2" | tee -a "$LOG"
if [ "$SUM1" != "$SUM2" ]; then echo "COPY MISMATCH - RAM copy kept" | tee -a "$LOG"; exit 4; fi
rm -f "$RAM"
echo "$SUM1  $NAME.cs8" > "$LOCAL/$NAME.sha256"
cat > "$LOCAL/$NAME.txt" <<META
NavIC L1 / GPS L1 sky recording
file:        $NAME.cs8
format:      complex int8 (I,Q interleaved), 8.000 Msps, centre 1575.420 MHz (IF 0)
front end:   HackRF One r7, 7-MHz baseband filter, RF amp on, LNA 32 dB, VGA 30 dB, antenna power off
antenna:     rooftop multi-band active antenna, 25 m HLF-400, bias-T + inline LNA (as in the paper)
reference:   20.108493703 N, 73.953308936 E, 532.373 m (ITRF2020, epoch 2026.930, CSRS-PPP)
start (host clock): $START
end   (host clock): $END
duration:    $DUR s, size $SZ bytes, readings below full rate: $SHORT
sha256:      $SUM1
replay:      l1_rx --file $NAME.cs8 --fs 8e6
META
echo "COPY VERIFIED - $(date -Is) done" | tee -a "$LOG"
