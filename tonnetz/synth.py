"""
Pure-stdlib WAV synthesizer for parsimonious chord progressions.

Uses Python's built-in `wave`, `math`, and `struct` modules only—no external audio
dependencies. Renders each triad with a soft warm timbre (fundamental + gentle
2nd/3rd harmonics) and smooth cosine attack/release envelopes so the single-note
voice-leading moves are clearly audible without clicks.
"""

import math
from pathlib import Path
import struct
import wave

SAMPLE_RATE = 44100


def midi_to_hz(midi):
    """Convert MIDI note number to frequency in Hz (A4 = MIDI 69 = 440 Hz)."""
    return 440.0 * (2.0 ** ((midi - 69) / 12.0))


def _envelope(t, duration, attack=0.04, release=0.08):
    """Smooth raised-cosine attack/release envelope in [0, 1]."""
    if t < attack:
        return 0.5 * (1.0 - math.cos(math.pi * t / attack))
    if t > duration - release:
        rem = max(0.0, duration - t)
        return 0.5 * (1.0 - math.cos(math.pi * rem / release))
    return 1.0


def synthesize_voicings(
    voicings,
    out_path,
    chord_duration=0.95,
    gap=0.05,
    volume=0.72,
):
    """Write a 16-bit mono WAV file playing the sequence of MIDI triad voicings."""
    frames = []
    n_chord_samples = int(SAMPLE_RATE * chord_duration)
    n_gap_samples = int(SAMPLE_RATE * gap)
    silence = struct.pack("<h", 0) * n_gap_samples

    # Gentle harmonic weights (organ/electric-piano warmth)
    harmonics = ((1.0, 1.00), (2.0, 0.30), (3.0, 0.10))
    norm = sum(w for _, w in harmonics) * 3.0  # 3 voices per triad

    for voicing in voicings:
        freqs = [midi_to_hz(m) for m in voicing]
        buf = bytearray()
        for i in range(n_chord_samples):
            t = i / SAMPLE_RATE
            env = _envelope(t, chord_duration)
            sample = 0.0
            for f in freqs:
                two_pi_f_t = 2.0 * math.pi * f * t
                for mult, weight in harmonics:
                    sample += weight * math.sin(mult * two_pi_f_t)
            val = int(max(-1.0, min(1.0, (sample / norm) * env * volume)) * 32767)
            buf.extend(struct.pack("<h", val))
        frames.append(bytes(buf))
        if n_gap_samples:
            frames.append(silence)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with wave.open(str(out_path), "wb") as wf:
        wf.setnchannels(1)
        wf.setsampwidth(2)  # 16-bit PCM
        wf.setframerate(SAMPLE_RATE)
        wf.writeframes(b"".join(frames))

    return out_path