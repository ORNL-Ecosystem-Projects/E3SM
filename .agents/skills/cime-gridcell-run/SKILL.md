---
name: cime-gridcell-run
description: Set up, build, run, and verify a named single-gridcell E3SM/ELM CIME case outside the OLMT workflow, including controlled restarts and Docker or Pathfinder execution.
---

# Direct ELM CIME case workflow

Use this skill for a user-authorized direct CIME case. Keep the scientific choice of parameters and physics with the user or the current lead; this workflow handles execution and evidence.

Before changing a case, record the exact checkout and commit, dirty source state, executable, machine/container, source case and restart, target case and run paths, requested differences, and expected terminal date. Give every experiment a distinct case and run directory. Check that its parameter, surface, domain, forcing, and restart inputs are present. Inspect effective `lnd_in` and XML after setup, not only the intended settings.

For Docker `SATM_ELM`/ICB site cases, verify `-DCPL_BYPASS` in compiled driver and ELM flags. Use `./case.setup --disable-git` and the configured `./case.submit --no-batch`. If sandbox access to the Docker socket fails, retry the same narrow Docker command with the execution tool's permissioned mode; never change socket permissions or infer that output is missing. For Pathfinder, use a login shell, check account and CPU allocation, and submit with `./case.submit`.

Clone a working case rather than editing a running case. Share an executable with `create_clone --keepexe` only when source and build options are compatible; otherwise build in an isolated `EXEROOT`. Stage `domain.nc` in a new `RUNDIR` before submission when CIME requires it. Keep balance checks active. Do not disable them to make a run finish.

For accelerated-to-final spinup, require the terminal ELM restart and verify its date. Start the final case with `RUN_TYPE=startup`, `finidat` pointing to that ELM restart, normal `-bgc_spinup` setting, and the intended new start date. ELM's pool conversion is first-step only; a CIME `branch` carries the old timestep count and can abort. Confirm the log reports conversion of accelerated SOM and deadwood pools. Do not compare raw accelerated stocks directly with final-spinup stocks.

`case.submit` success alone is insufficient. Check the same attempt's `CaseStatus`, `e3sm.log`, `lnd.log`, final history time, and expected ELM and coupler restarts. If a run fails, report the first substantive error and date, preserve logs and partial output, and repair only the diagnosed cause. Report the effective differences, processor count, completion evidence, and exact output directory.
