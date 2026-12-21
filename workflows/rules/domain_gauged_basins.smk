# gauged_basins: is each gauged basin's channel network one straight chi line?
#
# The chi step of the gauged-basin survey, for DEMs that are already on disk.
# The unit of work is a group: one DEM and the sample points inside it.
#   1. lsdtt-chi-analysis snaps each point by its reported area, makes its
#      basin, and scores one straight chi-elevation line over the m/n list;
#   2. the scores are compared with the cutoffs in `candidate_criteria`, for a
#      table of every basin that says which cutoffs it fails;
#   3. when lsdviztools3 is found (see `figures`): the chi-elevation profile of
#      every scored basin with the misfit from that line under it.
#
# Configuration: config/gauged_basins.yaml. Outputs:
#   <io.root>/<run_id>/groups/<group>/   lsdtt-chi-analysis outputs
#   <io.root>/<run_id>/candidates.csv    every point: scores, is_candidate, reasons
#   <io.root>/<run_id>/figures/          PNGs

import csv as _csv

GB = config.get("gauged_basins") or {}
GB_ON = config["analysis"]["module"] == "gauged_basins"
GB_DIR = f"{config['io']['root']}/{config['run_id']}"
GB_FIGURE_COMMAND = "lsdviz3-chi-linearity"


def gb_path(value, base=None):
    """Absolute path, with $VARIABLES expanded; relative to `base` when given."""
    value = os.path.expandvars(os.path.expanduser(str(value)))
    if "$" in value:
        raise ValueError(f"gauged_basins: environment variable not set in {value!r}")
    if base and not os.path.isabs(value):
        value = os.path.join(base, value)
    return workflow_path(value)


def gb_groups():
    """{group: {dem, points, lithology}} from groups_fname; paths in it are
    relative to the folder the table is in."""
    if not GB.get("groups_fname"):
        raise ValueError("gauged_basins.groups_fname is not set: give a CSV with the columns "
                         "group, dem_fname, points_fname")
    table = gb_path(GB["groups_fname"])
    wanted = set(str(g) for g in (GB.get("only_groups") or []))
    out = {}
    with open(table, newline="", encoding="utf-8-sig") as f:
        for row in _csv.DictReader(f):
            missing = [c for c in ("group", "dem_fname", "points_fname") if not (row.get(c) or "").strip()]
            if missing:
                raise ValueError(f"{table}: {', '.join(missing)} missing in {dict(row)}")
            name = row["group"].strip()
            if name in out:
                raise ValueError(f"{table}: group {name} is listed twice")
            base = os.path.dirname(table)
            lith = (row.get("lithology_fname") or "").strip()
            out[name] = {"dem": gb_path(row["dem_fname"].strip(), base),
                         "points": gb_path(row["points_fname"].strip(), base),
                         "lithology": gb_path(lith, base) if lith else None}
    unknown = sorted(wanted - set(out))
    if unknown:
        raise ValueError(f"gauged_basins.only_groups not in {table}: {', '.join(unknown)}")
    if wanted:
        out = {k: v for k, v in out.items() if k in wanted}
    if not out:
        raise ValueError(f"{table}: no groups")
    return out


GB_GROUPS = gb_groups() if GB_ON else {}


# Cutoffs of `candidate_criteria`: {key: (column, "min" | "max")}. The scores are
# lsdtt-chi-analysis columns; nothing is computed here.
GB_CUTOFFS = {
    "min_r2_linear_best": ("r2_linear_best", "min"),
    "min_durbin_watson": ("durbin_watson", "min"),
    "min_durbin_watson_trunk": ("durbin_watson_trunk", "min"),
    "max_bend_share": ("bend_share", "max"),
    "min_n_sources": ("n_sources", "min"),
}
# Cutoffs on the dams in the basin: {key: column of the basin table}. At or
# above the cutoff the basin is rejected. Applied only with dams_fname.
GB_DAM_CUTOFFS = {
    "max_allowed_dam_capacity_mcm": "max_dam_capacity_mcm",
    "max_allowed_dam_storage_mm": "dam_storage_mm",
}
GB_SWITCHES = ("exclude_mn_at_sweep_edge", "exclude_area_mismatch")


def gb_criteria():
    """candidate_criteria, checked. A cutoff set to null is not applied."""
    criteria = dict(GB.get("candidate_criteria") or {})
    unknown = sorted(set(criteria) - set(GB_CUTOFFS) - set(GB_DAM_CUTOFFS) - set(GB_SWITCHES))
    if unknown:
        raise ValueError(f"gauged_basins.candidate_criteria: unknown key(s) {', '.join(unknown)}; use "
                         f"{', '.join([*GB_CUTOFFS, *GB_DAM_CUTOFFS, *GB_SWITCHES])}")
    for key, value in criteria.items():
        is_switch = isinstance(value, bool)
        if value is not None and (is_switch != (key in GB_SWITCHES) or
                                  not (is_switch or isinstance(value, (int, float)))):
            raise ValueError(f"gauged_basins.candidate_criteria.{key}: "
                             f"{'true or false' if key in GB_SWITCHES else 'a number or null'} expected, "
                             f"got {value!r}")
    return criteria


def gb_dams():
    """The dams file, or None when dams are not looked at."""
    return gb_path(GB["dams_fname"]) if GB.get("dams_fname") else None


def gb_failed_criteria(basin, score, criteria):
    """The criteria a point fails; a score that is missing fails its cutoff."""
    # Dams first: they reject a basin whether or not it was scored. With no
    # dam of known capacity the column is nan, which rejects nothing.
    failed = [key for key, column in GB_DAM_CUTOFFS.items()
              if criteria.get(key) is not None and column in basin and float(basin[column]) >= criteria[key]]
    if score is None or score["status"] != "ok":
        return [*failed, "not_scored"]
    for key, (column, side) in GB_CUTOFFS.items():
        cutoff = criteria.get(key)
        if cutoff is None:
            continue
        try:
            value = float(score[column])
        except ValueError:
            value = float("nan")
        if not (value >= cutoff if side == "min" else value < cutoff):
            failed.append(key)
    if criteria.get("exclude_mn_at_sweep_edge") and score["mn_at_sweep_edge"] != "0":
        failed.append("exclude_mn_at_sweep_edge")
    if criteria.get("exclude_area_mismatch") and basin["area_check"] == "mismatch":
        failed.append("exclude_area_mismatch")
    return failed


if GB_ON:
    gb_criteria()    # stop on a bad cutoff before any job runs


wildcard_constraints:
    gbgroup=item_name_pattern(GB_GROUPS)


def gb_figures():
    return bool(GB.get("chi_figures", True)) and lsdviz3_has(GB_FIGURE_COMMAND)


def gb_chi_text(wc):
    group = GB_GROUPS[wc.gbgroup]
    forced = {"sample_points_fname": group["points"],
              "write_sample_basin_chi_steady_state_tables": True}
    if group["lithology"]:
        forced["lithology_fname"] = group["lithology"]
    if gb_dams():
        forced["dams_fname"] = gb_dams()
    user = merged_cli_parameters("gauged_basins.chi_analysis", GB.get("chi_analysis"))
    if gb_figures():
        user["write_sample_basin_chi_steady_state_points"] = True    # what the figures draw
    return render_param_file(
        "gauged_basins.chi_analysis",
        io_block(group["dem"], f"{GB_DIR}/groups/{wc.gbgroup}", wc.gbgroup),
        user, forced, comment=f"gauged_basins workflow, run {config['run_id']}: lsdtt-chi-analysis")


# The parameter file is written by the shell command, not by a `run:` rule: that
# would start another Python process per group, which costs more than the chi
# analysis itself.
rule gauged_basins_chi:
    input:
        dem=lambda wc: GB_GROUPS[wc.gbgroup]["dem"],
        points=lambda wc: GB_GROUPS[wc.gbgroup]["points"]
    output:
        param=f"{GB_DIR}/groups/{{gbgroup}}/chi_analysis.param",
        basins=f"{GB_DIR}/groups/{{gbgroup}}/{{gbgroup}}_sample_basins.csv",
        scores=f"{GB_DIR}/groups/{{gbgroup}}/{{gbgroup}}_sample_basins_chi_steady_state.csv"
    log:
        f"{GB_DIR}/logs/{{gbgroup}}_chi_analysis.log"
    params:
        text=gb_chi_text,
        exe=lambda wc: lsdtt_exe("chi_analysis"),
        run_dir=lambda wc: f"{GB_DIR}/groups/{wc.gbgroup}",
        param_name="chi_analysis.param"
    message:
        "gauged_basins [{wildcards.gbgroup}]: lsdtt-chi-analysis"
    shell:
        "mkdir -p {params.run_dir} && printf '%s' {params.text:q} > {output.param} && " + CLI_SHELL


rule gauged_basins_candidates:
    input:
        basins=[f"{GB_DIR}/groups/{g}/{g}_sample_basins.csv" for g in GB_GROUPS],
        scores=[f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv" for g in GB_GROUPS]
    output:
        f"{GB_DIR}/candidates.csv"
    params:
        criteria=gb_criteria() if GB_ON else {},
        id_columns=[c.strip() for c in str((GB.get("chi_analysis") or {}).get("sample_points_id_columns")
                                           or "sample_id").split(",")]
    message:
        "gauged_basins: candidate basins"
    run:
        ids = params.id_columns
        header, rows = None, []
        for group, basins_fname, scores_fname in zip(GB_GROUPS, input.basins, input.scores):
            with open(scores_fname, newline="", encoding="utf-8") as f:
                reader = _csv.DictReader(f)
                score_columns = [c for c in reader.fieldnames if c not in ids]
                scores = {tuple(r[c] for c in ids): r for r in reader}
            with open(basins_fname, newline="", encoding="utf-8") as f:
                reader = _csv.DictReader(f)
                basin_columns = [c for c in reader.fieldnames if c not in ids]
                basins = list(reader)
            # Both tables have a `status`: the basin's, and the score's.
            renamed = {c: f"chi_{c}" if c in basin_columns else c for c in score_columns}
            if header is None:
                header = ["group", *ids, "is_candidate", "failed_criteria", *basin_columns, *renamed.values()]
            for basin in basins:
                score = scores.get(tuple(basin[c] for c in ids))
                failed = gb_failed_criteria(basin, score, params.criteria)
                rows.append({"group": group, **basin, "is_candidate": int(not failed),
                             "failed_criteria": ";".join(failed),
                             **({renamed[c]: score[c] for c in score_columns} if score else {})})
        with open(output[0], "w", newline="", encoding="utf-8") as f:
            writer = _csv.DictWriter(f, fieldnames=header, restval="")
            writer.writeheader()
            writer.writerows(rows)
        print(f"gauged_basins: {sum(r['is_candidate'] for r in rows)} candidates of {len(rows)} points")


rule gauged_basins_chi_figures:
    input:
        scores=[f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv" for g in GB_GROUPS]
    output:
        directory(f"{GB_DIR}/figures")
    log:
        f"{GB_DIR}/logs/figures_chi_linearity.log"
    params:
        options=GB.get("chi_figure_options") or {}
    message:
        "gauged_basins: chi-elevation profiles and misfits (lsdviztools3)"
    run:
        # A directory output: the number of pages depends on how many basins
        # were scored. Snakemake empties it before the rule runs.
        points = [p.replace("_chi_steady_state.csv", "_chi_steady_state_points.csv") for p in input.scores]
        # YAML reads an unquoted on / off as true / false.
        options = [x for key, value in params.options.items()
                   for x in ("--" + key.replace("_", "-"),
                             {True: "on", False: "off"}[value] if isinstance(value, bool) else str(value))]
        run_lsdviz3(log[0], GB_FIGURE_COMMAND, "--points", *points, "--out-dir", output[0],
                    "--out-prefix", config["run_id"], *options)


def gauged_basins_targets():
    if not GB_ON:
        return []
    outs = [f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv" for g in GB_GROUPS]
    outs.append(f"{GB_DIR}/candidates.csv")
    if gb_figures():
        outs.append(f"{GB_DIR}/figures")
    return outs


def gauged_basins_manifest():
    return [f"{GB_DIR}/candidates.csv"] + [p for g in GB_GROUPS for p in (
        f"{GB_DIR}/groups/{g}/chi_analysis.param", f"{GB_DIR}/groups/{g}/{g}_sample_basins.csv",
        f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv")]
