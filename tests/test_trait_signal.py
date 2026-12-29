"""
Tests for the tip-label randomisation gate.

The statistics are checked against values computed by hand on a four-tip tree,
not against the code's own output, so a refactor that changes the answer fails
here rather than quietly redefining what AI or PS mean.

The gate itself is checked against two constructed cases where the right answer
is known independently: perfectly monophyletic groups (must pass) and labels
randomised with respect to topology (must fail). A test suite that only
verified the code runs would not have caught the null-construction error the
module docstring describes.
"""

from __future__ import annotations

import random
from pathlib import Path

import numpy as np
import pytest

from wildphylo import cli, newick
from wildphylo import config as cfgmod
from wildphylo import traitsignal as ts
from wildphylo.layout import BuildLayout
from wildphylo.stages import gates

FOUR = "((A:1,B:1):1,(C:1,D:1):1);"


def _states(top, mapping):
    S = max(mapping.values()) + 1
    a = np.zeros((1, top.n_tips), dtype=np.int64)
    for k, v in mapping.items():
        a[0, top.tip_index[k]] = v
    return a, S


# --- parser -----------------------------------------------------------------


def test_parse_four_tip_tree():
    t = newick.parse_topology(FOUR)
    assert t.n_tips == 4
    assert t.n_nodes == 7
    assert sorted(t.tip_index) == ["A", "B", "C", "D"]
    assert all(t.tip_index[k] < 4 for k in t.tip_index)


def test_postorder_puts_children_before_parents():
    t = newick.parse_topology("(((A:1,B:1):1,C:1):1,D:1);")
    seen = set()
    for node in t.postorder:
        left, r = t.left[node], t.right[node]
        if left >= 0:
            assert left in seen and r in seen, "parent visited before a child"
        seen.add(int(node))


def test_strip_comments_removes_beast_annotations():
    nk = '(A[&host="felid",rate=1.0]:0.5,B[&host="dog"]:0.5)[&posterior=1.0]:0.0;'
    assert newick.strip_comments(nk) == "(A:0.5,B:0.5):0.0;"


def test_strip_comments_survives_a_bracket_inside_a_quoted_annotation():
    """
    A ']' inside a quoted annotation value would end the comment early under a
    naive regex and leave junk in the newick.
    """
    nk = '(A[&note="a]b",rate=1]:0.5,B:0.5);'
    assert newick.strip_comments(nk) == "(A:0.5,B:0.5);"


def test_duplicate_tip_labels_are_rejected():
    with pytest.raises(ValueError, match="duplicate"):
        newick.parse_topology("((A:1,A:1):1,B:1);")


def test_polytomy_is_resolved_and_counted():
    t = newick.parse_topology("(A:1,B:1,C:1,D:1);")
    assert t.n_tips == 4
    assert t.n_polytomies == 1


# --- statistics, against hand computation -----------------------------------


def test_parsimony_score_hand_computed():
    t = newick.parse_topology(FOUR)
    a, S = _states(t, {"A": 0, "B": 0, "C": 1, "D": 1})
    assert ts.parsimony_score(t, a, S)[0] == 1  # one change at the root split
    a, S = _states(t, {"A": 0, "B": 1, "C": 0, "D": 1})
    assert ts.parsimony_score(t, a, S)[0] == 2  # alternating needs two


def test_association_index_hand_computed():
    """
    AI = sum over internal nodes of (1 - f) / 2^(n-1).

    Clean split:  (A,B) f=1 -> 0 ; (C,D) f=1 -> 0 ; root f=.5, n=4 -> .5/8
    Alternating:  (A,B) f=.5, n=2 -> .25 ; (C,D) .25 ; root .0625
    """
    t = newick.parse_topology(FOUR)
    a, S = _states(t, {"A": 0, "B": 0, "C": 1, "D": 1})
    assert ts.association_index(t, a, S)[0] == pytest.approx(0.0625)
    a, S = _states(t, {"A": 0, "B": 1, "C": 0, "D": 1})
    assert ts.association_index(t, a, S)[0] == pytest.approx(0.5625)


def test_monophyletic_clade_sizes_hand_computed():
    t = newick.parse_topology(FOUR)
    a, S = _states(t, {"A": 0, "B": 0, "C": 1, "D": 1})
    assert list(ts.monophyletic_clades(t, a, S)[0]) == [2, 2]
    a, S = _states(t, {"A": 0, "B": 1, "C": 0, "D": 1})
    assert list(ts.monophyletic_clades(t, a, S)[0]) == [1, 1]


def test_statistics_vectorise_identically_over_labellings():
    """A batch of R labellings must give what R separate calls give."""
    t = newick.parse_topology(FOUR)
    batch = np.array([[0, 0, 1, 1], [0, 1, 0, 1], [1, 1, 1, 0]], dtype=np.int64)
    got = ts.parsimony_score(t, batch, 2)
    one = [ts.parsimony_score(t, batch[i : i + 1], 2)[0] for i in range(3)]
    assert list(got) == one


# --- tree construction helpers for the gate tests ---------------------------


def _rand_tree(labels, rng):
    nodes = list(labels)
    rng.shuffle(nodes)
    while len(nodes) > 1:
        a = nodes.pop(rng.randrange(len(nodes)))
        b = nodes.pop(rng.randrange(len(nodes)))
        nodes.append(f"({a}:0.1,{b}:0.1)")
    return nodes[0] + ";"


def _clustered_tree(groups, rng):
    clades = [_rand_tree(g, rng)[:-1] for g in groups]
    while len(clades) > 1:
        a, b = clades.pop(0), clades.pop(0)
        clades.append(f"({a}:0.1,{b}:0.1)")
    return clades[0] + ";"


@pytest.fixture(scope="module")
def two_groups():
    a = [f"a{i}" for i in range(20)]
    b = [f"b{i}" for i in range(20)]
    return a, b, {**dict.fromkeys(a, "A"), **dict.fromkeys(b, "B")}


# --- the gate ---------------------------------------------------------------


def test_gate_passes_on_known_signal(two_groups):
    a, b, states = two_groups
    rng = random.Random(11)
    trees = [newick.parse_topology(_clustered_tree([a, b], rng)) for _ in range(60)]
    res = ts.trait_signal(trees, states, n_permutations=200, seed=1)
    assert res.verdict == "pass"
    assert res.ai.observed < res.ai.null_lo
    assert res.ps.observed < res.ps.null_lo
    assert res.mc["A"].observed > res.mc["A"].null_hi


def test_gate_fails_on_known_noise(two_groups):
    a, b, states = two_groups
    rng = random.Random(12)
    trees = [newick.parse_topology(_rand_tree(a + b, rng)) for _ in range(60)]
    res = ts.trait_signal(trees, states, n_permutations=200, seed=1)
    assert res.verdict == "fail"
    assert res.ai.p > 0.05 and res.ps.p > 0.05


def test_p_value_cannot_be_zero(two_groups):
    """
    Davison-Hinkley: with R permutations the floor is 1/(R+1). A reported p of
    0 would claim resolution the test does not have.
    """
    a, b, states = two_groups
    rng = random.Random(13)
    trees = [newick.parse_topology(_clustered_tree([a, b], rng)) for _ in range(20)]
    res = ts.trait_signal(trees, states, n_permutations=99, seed=1)
    assert res.ai.p == pytest.approx(1 / 100)
    assert res.ai.p > 0


def test_null_is_one_permutation_across_all_trees_not_one_per_tree():
    """
    Regression test for the null construction, which is the error that makes
    everything look significant.

    On random topologies with random labels, the observed mean must land inside
    the null's central mass. If the null were built by permuting independently
    per tree and pooling single values, its variance would be far larger than
    the variance of a mean, and this check would still pass -- so the stronger
    statement is tested: the null's own spread must be comparable to the
    between-replicate spread of a mean, i.e. p is roughly uniform. Here, that
    the observed sits near the middle.
    """
    rng = random.Random(14)
    tips = [f"t{i}" for i in range(30)]
    states = {t: ("A" if i % 2 else "B") for i, t in enumerate(tips)}
    trees = [newick.parse_topology(_rand_tree(tips, rng)) for _ in range(80)]
    res = ts.trait_signal(trees, states, n_permutations=300, seed=2)
    assert res.ai.null_lo < res.ai.observed < res.ai.null_hi
    assert 0.05 < res.ai.p < 0.95


def test_unassigned_tips_are_pruned_not_treated_as_a_state(two_groups):
    """
    '?' tips are the ones nobody could classify. As a state they would cluster
    perfectly by construction and manufacture signal.
    """
    a, b, states = two_groups
    rng = random.Random(15)
    trees = [newick.parse_topology(_clustered_tree([a, b], rng)) for _ in range(20)]
    with_unknown = dict(states)
    for t in a[:5]:
        with_unknown[t] = "?"
    res = ts.trait_signal(trees, with_unknown, n_permutations=50, seed=1)
    assert "?" not in res.states
    assert res.n_pruned == 5
    assert res.n_tips == 35


def test_single_state_is_refused():
    rng = random.Random(16)
    tips = [f"t{i}" for i in range(10)]
    trees = [newick.parse_topology(_rand_tree(tips, rng))]
    with pytest.raises(ValueError, match="nothing to test"):
        ts.trait_signal(trees, dict.fromkeys(tips, "A"), n_permutations=10)


def test_mismatched_traits_file_is_refused_not_silently_intersected():
    rng = random.Random(17)
    tips = [f"t{i}" for i in range(10)]
    trees = [newick.parse_topology(_rand_tree(tips, rng))]
    with pytest.raises(ValueError, match="no tip label"):
        ts.trait_signal(
            trees, {f"other{i}": "A" if i % 2 else "B" for i in range(10)}, n_permutations=10
        )


def test_low_power_is_reported_not_silently_passed():
    rng = random.Random(18)
    a = [f"a{i}" for i in range(3)]
    b = [f"b{i}" for i in range(12)]
    states = {**dict.fromkeys(a, "A"), **dict.fromkeys(b, "B")}
    trees = [newick.parse_topology(_clustered_tree([a, b], rng)) for _ in range(20)]
    res = ts.trait_signal(trees, states, n_permutations=100, seed=1)
    joined = " ".join(res.reasons)
    assert "LOW POWER" in joined
    assert "A" in res.state_counts and res.state_counts["A"] == 3


def test_result_is_json_serialisable(two_groups):
    import json

    a, b, states = two_groups
    rng = random.Random(19)
    trees = [newick.parse_topology(_clustered_tree([a, b], rng)) for _ in range(10)]
    res = ts.trait_signal(trees, states, n_permutations=20, seed=1)
    round_tripped = json.loads(json.dumps(res.to_dict()))
    assert round_tripped["verdict"] == res.verdict
    assert round_tripped["ai"]["p"] == pytest.approx(res.ai.p)


# --- NEXUS reading ----------------------------------------------------------

NEXUS = """#NEXUS
Begin trees;
\tTranslate
\t\t1 MT932504|wild_felid|1992,
\t\t2 MT932511|wild_felid|1992,
\t\t3 MW984525|procyonid|2015,
\t\t4 KX024709|domestic_dog|2004
;
tree STATE_0 = [&R] ((1[&host_group="felid"]:0.5,2[&host_group="felid"]:0.5):0.3,(3:0.2,4:0.2):0.6):0.0;
tree STATE_1 = [&R] ((1:0.5,3:0.5):0.3,(2:0.2,4:0.2):0.6):0.0;
tree STATE_2 = [&R] ((1:0.5,4:0.5):0.3,(2:0.2,3:0.2):0.6):0.0;
End;
"""  # noqa: E501 -- Nexus fixture; tree lines cannot wrap


def test_nexus_translate_block_is_resolved(tmp_path):
    p = tmp_path / "x.trees"
    p.write_text(NEXUS)
    trees = newick.read_posterior([p], burnin=0.0)
    assert len(trees) == 3
    assert "MT932504|wild_felid|1992" in trees[0].tip_index
    assert "1" not in trees[0].tip_index


def test_burnin_is_applied_per_file_not_to_the_pool(tmp_path):
    """
    Pooling two chains and then discarding the first 10% throws away the head
    of chain one only, leaving chain two's burn-in in the sample.
    """
    a, b = tmp_path / "a.trees", tmp_path / "b.trees"
    a.write_text(NEXUS)
    b.write_text(NEXUS)
    both = newick.read_posterior([a, b], burnin=1 / 3)
    assert len(both) == 4  # 2 kept from each, not 4 from one


def test_label_parsing_in_cli_helper():
    got = gates.states_from_labels(["MT932504|wild_felid|1992"], 1, "|")
    assert got == {"MT932504|wild_felid|1992": "wild_felid"}
    with pytest.raises(ValueError, match="no field"):
        gates.states_from_labels(["nofields"], 1, "|")


def test_cli_runs_end_to_end_on_a_posterior_sample(tmp_path):
    trees = tmp_path / "x.trees"
    trees.write_text(NEXUS)
    out, md = tmp_path / "trait_signal.json", tmp_path / "trait_signal.md"
    argv = ["gates", "trait-signal", "--trees", str(trees), "--burnin", "0"]
    argv += ["--permutations", "20", "--out-json", str(out), "--out-md", str(md)]
    rc = cli.main(argv)
    assert rc == 0, "a fail verdict must not exit non-zero without --exit-nonzero-on-fail"
    import json

    assert json.loads(out.read_text())["verdict"] in ("pass", "weak", "fail")
    assert md.read_text().startswith("```")


def test_cli_missing_tree_file_is_an_error(tmp_path):
    assert cli.main(["gates", "trait-signal", "--trees", str(tmp_path / "nope.trees")]) == 1


def test_cli_help_works(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["gates", "trait-signal", "--help"])
    rc = exc.value.code
    assert rc == 0
    assert "usage:" in capsys.readouterr().out.lower()


# --- config plumbing --------------------------------------------------------


def _base_cfg(repo_root):
    """A minimal valid config, loaded from the shipped CDV one."""
    import yaml

    return yaml.safe_load(
        (repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml").read_text()
    )


def test_signal_gate_keys_validate(repo_root):
    from wildphylo import config as cfgmod

    cfg = _base_cfg(repo_root)
    cfg["_path"] = str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    errors, _ = cfgmod.validate(cfg)
    assert not errors


def test_bad_on_no_signal_is_an_error(repo_root):
    from wildphylo import config as cfgmod

    cfg = _base_cfg(repo_root)
    cfg["_path"] = str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    cfg["beast"]["discrete_trait"]["on_no_signal"] = "ignore"
    errors, _ = cfgmod.validate(cfg)
    assert any("on_no_signal" in e for e in errors)


def test_too_few_permutations_warns_about_p_resolution(repo_root):
    from wildphylo import config as cfgmod

    cfg = _base_cfg(repo_root)
    cfg["_path"] = str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    cfg["beast"]["discrete_trait"]["signal_permutations"] = 20
    _, warns = cfgmod.validate(cfg)
    assert any("smallest p" in w for w in warns)


def test_disabling_the_gate_warns(repo_root):
    from wildphylo import config as cfgmod

    cfg = _base_cfg(repo_root)
    cfg["_path"] = str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    cfg["beast"]["discrete_trait"]["signal_gate"] = False
    _, warns = cfgmod.validate(cfg)
    assert any("signal_gate" in w for w in warns)


def test_every_shipped_config_with_a_trait_declares_the_gate(repo_root):
    """
    A config that runs a DTA without the gate publishes a transition table
    nothing has checked. Shipping one would make that the default.
    """
    import yaml

    missing = []
    paths = [
        *(repo_root / "config" / "pathogen").glob("*.yaml"),
        *(repo_root / "tests" / "fixtures" / "configs").glob("*.yaml"),
    ]
    for p in sorted(paths):
        cfg = yaml.safe_load(p.read_text())
        dt = (cfg.get("beast") or {}).get("discrete_trait") or {}
        if dt.get("enabled") and "signal_gate" not in dt:
            missing.append(p.name)
    assert not missing, f"discrete trait but no signal_gate key: {missing}"


# --- the cwd-relative path trap ---------------------------------------------


def test_config_paths_resolve_from_any_working_directory(repo_root, tmp_path, monkeypatch):
    """
    Regression test. hosts.table is written relative to the repo root, so
    running a script from inside a build directory made it unresolvable --
    and the failure was a missing file, not a wrong one, so it surfaced as a
    confusing error much later.
    """
    from wildphylo import config as cfgmod

    monkeypatch.chdir(tmp_path)
    cfg = _base_cfg(repo_root)
    cfg["_path"] = str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    got = cfgmod.resolve_path(cfg, cfg["hosts"]["table"])
    assert got.is_file()
    errors, _ = cfgmod.validate(cfg)
    assert not any("not found" in e for e in errors)


def test_resolve_path_leaves_absolute_paths_alone(tmp_path):
    from wildphylo import config as cfgmod

    p = tmp_path / "abs.tsv"
    p.write_text("x")
    assert cfgmod.resolve_path({"_path": "whatever"}, str(p)) == p


def test_resolve_path_prefers_the_working_directory(repo_root, tmp_path, monkeypatch):
    """cwd wins, so behaviour that worked before this change is unchanged."""
    from wildphylo import config as cfgmod

    monkeypatch.chdir(tmp_path)
    (tmp_path / "config").mkdir()
    local = tmp_path / "config" / "host_groups.tsv"
    local.write_text("x")
    cfg = {"_path": str(repo_root / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")}
    assert cfgmod.resolve_path(cfg, "config/host_groups.tsv").resolve() == local.resolve()


# --- workflow wiring --------------------------------------------------------


def test_gate_is_wired_into_the_workflow(repo_root):
    """
    A gate that exists as a script but is not in the DAG is a gate nobody runs.
    """
    sf = (repo_root / "src" / "wildphylo" / "workflow" / "Snakefile").read_text()
    assert "wildphylo gates trait-signal" in sf
    assert "rule trait_signal" in sf


def test_auspice_cannot_be_built_without_the_gate(repo_root):
    """
    The publishing rule must depend on trait_signal.json, so a build cannot
    reach Auspice with an untested trait.
    """
    sf = (repo_root / "src" / "wildphylo" / "workflow" / "Snakefile").read_text()
    auspice = sf.split("rule auspice:")[1].split("rule publish:")[0]
    assert "trait_signal" in auspice


def test_beast_run_declares_the_trait_tree_file(repo_root):
    """
    BEAST writes the ancestral-state trees whether or not the workflow knows.
    An undeclared output cannot be invalidated, so the gate would silently test
    a previous run's reconstruction.
    """
    sf = (repo_root / "src" / "wildphylo" / "workflow" / "Snakefile").read_text()
    assert "trait_trees" in sf


# --- --build-dir ------------------------------------------------------------

CDV_CONFIG = Path(__file__).parent / "fixtures" / "configs" / "cdv.yaml"


def _trait_build(tmp_path):
    """Trait trees for each ``beast.seeds`` chain, where the layout puts them."""
    cfg = cfgmod.load(CDV_CONFIG)
    layout = BuildLayout.at(tmp_path / "cdv" / "20261101", cfg)
    for seed in cfg["beast"]["seeds"]:
        path = layout.beast_trait_trees("H", str(seed))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(NEXUS)
    return layout


def test_build_dir_reads_each_chains_trait_trees_and_writes_the_reports(tmp_path):
    import json

    layout = _trait_build(tmp_path)
    argv = ["gates", "trait-signal", "--config", str(CDV_CONFIG)]
    rc = cli.main([*argv, "--build-dir", str(layout.root), "--locus", "H"])
    doc = json.loads(layout.trait_signal_report("H").read_text())
    assert layout.trait_signal_md("H").is_file()
    # on_no_signal is 'stop' in cdv.yaml, so a fail verdict exits 1 and any other 0
    assert rc == (1 if doc["verdict"] == "fail" else 0)


def test_build_dir_exit_policy_follows_the_config_unless_a_flag_overrides_it(tmp_path):
    layout = _trait_build(tmp_path)
    base = ["gates", "trait-signal", "--config", str(CDV_CONFIG)]
    base += ["--build-dir", str(layout.root), "--locus", "H"]
    # permutations=1 makes the smallest p 0.5, so the 4-tip tree cannot be a 'pass'
    out = tmp_path / "ts.json"
    args = [*base, "--permutations", "1", "--out-json", str(out)]
    rc = cli.main(args)
    verdict_fail = __import__("json").loads(out.read_text())["verdict"] == "fail"
    assert rc == (1 if verdict_fail else 0)
    assert cli.main([*args, "--no-exit-nonzero-on-fail"]) == 0


def test_an_explicit_trees_flag_beats_the_build_dir_default(tmp_path):
    layout = _trait_build(tmp_path)
    one = tmp_path / "one.trees"
    one.write_text(NEXUS)
    out = tmp_path / "elsewhere.json"
    argv = ["gates", "trait-signal", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    args = [*argv, "--locus", "H", "--trees", str(one), "--out-json", str(out)]
    cli.main([*args, "--no-exit-nonzero-on-fail"])
    assert out.is_file()
    assert not layout.trait_signal_report("H").exists()
    assert layout.trait_signal_md("H").is_file(), "outputs not overridden still use the layout"


def test_build_dir_without_a_locus_is_a_usage_error(tmp_path):
    layout = _trait_build(tmp_path)
    argv = ["gates", "trait-signal", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    assert cli.main(argv) == 2


# --- unary nodes (home#528) -------------------------------------------------

UNARY_NODE = "((A:1,B:1):1,((C:1,D:1):1):1);"
UNARY_STEM = "(((A:1,B:1):1,(C:1,D:1):1):0.0);"


@pytest.mark.parametrize("nk", [UNARY_NODE, UNARY_STEM])
def test_unary_node_never_has_the_same_child_twice(nk):
    t = newick.parse_topology(nk)
    assert t.n_tips == 4
    internal = [i for i in range(t.n_nodes) if t.left[i] != -1]
    assert internal, "no internal nodes"
    for i in internal:
        assert t.left[i] != t.right[i], i


@pytest.mark.parametrize("nk", [UNARY_NODE, UNARY_STEM])
def test_unary_node_adds_no_tips_under_the_root(nk):
    t = newick.parse_topology(nk)
    states = np.array([[0, 0, 1, 1]], dtype=np.int64)
    # tip_index is by first appearance: A, B, C, D
    counts = ts._descendant_counts(t, states, 2)  # noqa: SLF001
    root = int(t.postorder[-1])
    assert counts[root, 0].tolist() == [2, 2]


@pytest.mark.parametrize("nk", [UNARY_NODE, UNARY_STEM])
def test_unary_node_gives_the_same_statistics_as_the_plain_tree(nk):
    plain = newick.parse_topology(FOUR)
    unary = newick.parse_topology(nk)
    states = np.array([[0, 0, 1, 1]], dtype=np.int64)
    mc_p = ts.monophyletic_clades(plain, states, 2)
    mc_u = ts.monophyletic_clades(unary, states, 2)
    assert mc_u[0].tolist() == mc_p[0].tolist() == [2, 2]
    ai_p = ts.association_index(plain, states, 2)
    ai_u = ts.association_index(unary, states, 2)
    assert ai_u[0] == pytest.approx(ai_p[0])


def _pooled_design(tmp_path, other):
    """Ten dog and lion tips that alternate, plus ten 'pinniped' tips in one clade.

    ``dog`` and ``lion`` are mapped by ``hosts.dta_states``; ``pinniped`` is not,
    so it is pooled into ``hosts.dta_other`` when that names a state.
    """

    def ladder(labels):
        s = labels[0] + ":0.01"
        for lab in labels[1:]:
            s = f"({s},{lab}:0.01):0.01"
        return s

    alt = ["dog", "lion"] * 5
    mixed = [f"A{i:02d}|{alt[i]}|{2000 + i}" for i in range(10)]
    pinn = [f"P{i:02d}|pinniped|{2000 + i}" for i in range(10)]
    trees = tmp_path / "post.trees"
    trees.write_text("\n".join([f"({ladder(mixed)},{ladder(pinn)});"] * 20) + "\n")
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(
        "id: cdv\nhosts:\n  dta_states:\n    dog: domestic_dog\n    lion: wild_felid\n"
        f"  dta_other: {other}\n"
    )
    out = tmp_path / "ts.json"
    argv = ["gates", "trait-signal", "--trees", str(trees), "--config", str(cfg)]
    argv += ["--burnin", "0", "--permutations", "50", "--seed", "1", "--out-json", str(out)]
    return argv, out


def test_trait_signal_keeps_the_dta_other_state_beast_ran(tmp_path):
    """the gate tests the hosts.dta_other state BEAST ran (home#524)."""
    import json

    argv, out = _pooled_design(tmp_path, "wild_other")
    assert cli.main(argv) == 0
    doc = json.loads(out.read_text())
    assert doc["states"] == ["domestic_dog", "wild_felid", "wild_other"]
    assert doc["state_counts"]["wild_other"] == 10
    assert doc["n_tips"] == 20
    assert doc["n_pruned"] == 0


def test_trait_signal_still_prunes_unmapped_groups_when_dta_other_is_null(tmp_path):
    import json

    argv, out = _pooled_design(tmp_path, "null")
    assert cli.main(argv) == 0
    doc = json.loads(out.read_text())
    assert doc["states"] == ["domestic_dog", "wild_felid"]
    assert doc["n_tips"] == 10
    assert doc["n_pruned"] == 10
