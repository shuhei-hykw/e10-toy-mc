# e10-toy-mc

Standalone ROOT toy Monte Carlo generators for J-PARC E10, the
(K-,pi+) study of neutron-rich Lambda hypernuclei.  Each generator is
a ROOT macro built with ACLiC that samples a reaction with
`TGenPhaseSpace`, applies the channel's own angular distribution or
Fermi motion where relevant, and writes a flat `TTree`.

These predate the python framework in `reaction-kinematics`, whose
`module/channels.py` is a port of these recipes; the two are kept
side by side so the python results can be checked against the
original generators.

## Layout

- `gen/<channel>/gen_*.C` — one generator per reaction and target.
  `memo.txt` next to a generator records that channel's branch
  indexing conventions (which tree index is which particle).
- `gen/include/` — `HadronMass.hh`, `NuclearMass.hh`, shared by all
  generators.
- `gen/hoge/` — scratch copy, kept only for reference.
- `macro/` — display macros (`dispKpK0n_onBe.C`, `dispKBe9Li9.C`,
  `drawInclusive.C`, `drawExclusive.C`, `calc_beta_gamma.C`).
- `pic/` — reference plots produced from the outputs.

Channels: `KBe9K0Li9`, `KDecay`, `KpiHe9L`, `KpK0n`, `KpK0npi`,
`KpLn`, `KpLpipi`, `KpnKpi`, `KppSn`, `KpS1385pi`, `KpSpi`,
`KpSpipi`, `KpXiK`.

## Running

```shell
cd gen/KpK0n
root -l 'gen_onBe.C+'
```

ACLiC leaves `*_C.so`, `*_C.d` and a `*_ACLiC_dict_rdict.pcm` behind;
all three are ignored.

## Output

Generator output goes to `rootfile/` inside each channel directory.
Those are multi-GB files (18.9 GB in total for `KpK0n` and
`KBe9K0Li9` alone), so `rootfile` is not a real directory here but a
symlink into an out-of-tree data area, and is git-ignored:

```shell
# macOS: ~/out-of-sync is never touched by iCloud
ln -s $HOME/out-of-sync/e10-data/sim/gen/KpK0n/rootfile \
      gen/KpK0n/rootfile
```

On KEKCC the same directories live under the group disk.  Nothing in
the repository refers to the outputs by absolute path, so the symlink
target is free to differ per machine.
