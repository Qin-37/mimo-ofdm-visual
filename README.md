# MIMO-OFDM Visual Walkthrough

A single MATLAB script that walks through a wireless MIMO-OFDM link and saves
six figures, intended as a teaching/demo aid rather than a BER study.

## Figures produced

1. system block diagram
2. transmit and receive waveforms
3. channel impulse response
4. channel frequency response
5. constellation before and after detection
6. BER comparison

## Layout

```
code/wireless_mimo_ofdm_visual.m
figures/    the six PNG figures
data/       cached results (.mat)
docs/       original requirement sheet
```

## Running

```matlab
cd code
wireless_mimo_ofdm_visual
```
