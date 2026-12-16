"""Auto rotation avoids bonds clipped to a stub between two labels (inbox 2026-12-07: a σ-allyl
Pd⁺(PPh₃)₂ showed a 0.71 pt P–Pd stub at auto; chem._rotation_without_stubs). An explicit
`rotate` is kept: long bonds (stretch.py) then clear the stub, and with long_bonds: off validate
reports it (tests/broken/bond_clipped_to_stub.yaml)."""

from validate import validate

PPH3 = "P(c1ccccc1)(c1ccccc1)c1ccccc1"
CATION = f"[*:1]/C=C/C[Pd+](<-{PPH3})<-{PPH3}"


def _stubs(tmp_path, text):
    path = tmp_path / "spec.yaml"
    path.write_text(text)
    return [p for p in validate(path) if "a stub" in p]


def test_auto_rotation_avoids_the_stub(tmp_path):
    spec = f'preset: acs1996\nspecies:\n  cation: {{smiles: "{CATION}", abbreviate: [PPh3]}}\nlabels: {{1: R}}\n'
    assert _stubs(tmp_path, spec) == []


def test_explicit_rotation_keeps_the_stub(tmp_path):
    spec = (f'preset: acs1996\nspecies:\n  cation: {{smiles: "{CATION}", abbreviate: [PPh3], '
            f'orientation: {{rotate: 0}}, long_bonds: off}}\nlabels: {{1: R}}\n')
    assert any("(P–Pd)" in p for p in _stubs(tmp_path, spec))


def test_explicit_rotation_then_long_bonds(tmp_path):
    spec = (f'preset: acs1996\nspecies:\n  cation: {{smiles: "{CATION}", abbreviate: [PPh3], '
            f'orientation: {{rotate: 0}}}}\nlabels: {{1: R}}\n')
    assert _stubs(tmp_path, spec) == []


def test_aligned_species_avoids_the_stub(tmp_path):
    """The Tsuji–Trost cycle: the cation pinned to the square-planar oxidative-addition complex
    drew a 1.24 pt P–Pd stub; orient mode draws none."""
    spec = f"""preset: acs1996
species:
  pd0: {{smiles: "{PPH3}->[Pd]<-{PPH3}", abbreviate: [PPh3]}}
  oxadd: {{smiles: "Br[Pd@SP2](C/C=C/[*:1])(<-{PPH3})<-{PPH3}", abbreviate: [PPh3]}}
  cation: {{smiles: "{CATION}", abbreviate: [PPh3]}}
  product: {{smiles: "[*:1]/C=C/C[Cl:2]", align: false}}
  substrate: {{smiles: "[*:1]/C=C/CBr", align: false}}
labels: {{1: R, 2: Nu}}
cycle:
  start: pd0
  steps:
    - {{from: pd0, to: oxadd, label: oxidative addition, in: {{species: substrate}}}}
    - {{from: oxadd, to: cation, label: ionization, out: "Br−"}}
    - {{from: cation, to: pd0, label: nucleophilic attack, in: "Nu−", out: {{species: product}}}}
"""
    assert _stubs(tmp_path, spec) == []
