"""Check the actual presentation times (packet order may be reordered for B frames)."""
from fractions import Fraction
from pathlib import Path
from subprocess import check_output
import sys
import json

def verify_timing(path):
    q = json.loads(check_output([
        "ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries",
        "stream=time_base,avg_frame_rate:packet=pts,duration", "-of", "json", path]))
    v, = q["streams"]
    base = Fraction(v["time_base"])
    interval = Fraction(1, 60) / base
    packets = sorted((int(pkt["pts"]), int(pkt["duration"])) for pkt in q["packets"])
    if len(packets) != 4680 or Fraction(v["avg_frame_rate"]) != 60:
        raise ValueError(f"wrong frame count or rate: {len(packets)}, {v}")
    for i, (t, duration) in enumerate(packets):
        if t != interval*i or duration != interval:
            raise ValueError(f"frame {i}: expected pts {interval*i}, duration {interval}; got {t}, {duration}")
    print(f"{len(packets)} consecutive presentations, 1/60 s each; end {(t + duration)*base} s")

if __name__ == "__main__":
    verify_timing(Path(sys.argv[1]))
