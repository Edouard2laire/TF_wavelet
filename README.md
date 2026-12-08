<p align="center">
  <img src="doc/logo.png" alt="tfnirs logo" width="200">
</p>

# TF_wavelet

TF_wavelet is a plugin for [Brainstorm](https://neuroimage.usc.edu/brainstorm) that computes time-frequency decompositions using a continuous Morse wavelet transform. It is distributed in Brainstorm under the plugin name `tfnirs`.

## Supported modalities

- EEG / MEG
- SEEG
- fNIRS

The processes appear in Brainstorm under the *NIRS > Frequency* process group (category *Custom*).

## Processes

| Process | Input | Level | Output |
|---|---|---|---|
| `Time-frequency: Morse Wavelet` | Recordings (`data`) | Channel | `timefreq` file |
| `Time-frequency: Morse Wavelet(source)` | Source results (`results`) | Cortex (scouts) | `timefreq` file |

### Wavelet parameters

| Parameter | Description | EEG/MEG | fNIRS |
|---|---|---|---|
| Vanishing moment | Number of vanishing moments of the Morse wavelet | 5.3 | 1.5 |
| Order | Spectral decay of the wavelet | 40 | 20 |
| Nb levels | Number of voices (frequency resolution) | 1024 (default) | 1024 (default) |

A *Display wavelet* button in the process window shows the wavelet specifications for a given sampling frequency. An optional time window can restrict the analysis.

## Pipeline

In both cases, the signal is zero-padded to the next power of 2 before the transform, and the padding is removed from the output. The edges affected by the padding are flagged as invalid in `TFmask`. The data is processed in blocks to respect Brainstorm's memory limit (`MaxBlockSize`).

### Channel level (`Time-frequency: Morse Wavelet`)

Each channel is analyzed and normalized independently. Channels are grouped into clusters, either those selected by the user or, by default, one cluster per modality and channel group.

1. Load the selected channels and the time window, and zero-pad the signal.
2. Compute the continuous wavelet transform of each channel.
3. Apply the chosen measure (see [Output types](#output-types)).
4. **Normalize the time-frequency map of each channel** (see [Normalization](#normalization)).
5. Either save one time-frequency map per channel, or, with *Compute the average across channels/vertex* checked (default), save the mean and standard deviation across the channels of the cluster (one row per cluster).

### Along the cortex (`Time-frequency: Morse Wavelet(source)`)

The analysis is performed on the source time series of the vertices of each scout, selected from an atlas of the subject's cortex.

1. For each scout, extract the source time series of its vertices from the source results, and zero-pad the signal.
2. Compute the continuous wavelet transform of each vertex.
3. Apply the chosen measure (see [Output types](#output-types)).
4. **Average across the vertices of the scout** (running mean and variance).
5. **Normalize the averaged time-frequency map** (see [Normalization](#normalization)).
6. Save one time-frequency map per scout (`DataType = scout`).

The key difference between the two pipelines is the order of the normalization and the averaging.

| | Channel level | Along the cortex |
|---|---|---|
| Averaging unit | Channels of a cluster (optional) | Vertices of a scout |
| Order of operations | Normalize each channel, **then** average | Average vertices, **then** normalize |
| Standard deviation saved | Yes (when averaging) | No |

## Normalization

The time-frequency map is divided by a reference value, so power is expressed relative to the signal's own typical level. The reference is computed per channel (or per scout along the cortex) as follows:

1. At each time point, take the L2 norm of the map across frequencies.
2. Take the median of this value across time.

The result is one scalar per channel or scout, stored in the `ref` field of the output file.

**Multiple input files:** when several files are processed in the same run, the reference is computed on the **first file only** and reused unchanged for all subsequent files. Power values are therefore directly comparable across files (e.g. runs or sessions of the same subject), and changes in signal level between files are preserved rather than normalized away.

## Output types

The measure computed from the wavelet coefficients is selected in the process window:

| Option | Description | Saved measure |
|---|---|---|
| None | Complex wavelet coefficients are saved | `none` |
| Power | Power of the wavelet coefficients | `power` |
| Instantaneous energy | Instantaneous energy computed with the Teager-Kaiser energy operator (default) | `power` |

## Authors

- Edouard Delaire
- Léa Larreur
- Shahla Bakian Dogaheh
- Jean-Marc Lina
- Christophe Grova