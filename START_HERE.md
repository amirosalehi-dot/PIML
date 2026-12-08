# Start here

Read the [Phase 1 closeout](docs/PHASE1.md) and the [repository README](README.md) first. The [Phase 3 review package](docs/PHASE3_RESULTS.md) and [experimental corrections](docs/PHASE2_1_CORRECTIONS.md) describe the current checkpoint. The original Windsurf setup instructions below document the initial project workflow.

## Original Windsurf setup
Version 2 includes the research history. Begin with docs/EVIDENCE.md and docs/ROADMAP.md. See docs/METHODS.md for equations and docs/literature.csv for preliminary sources. The separate thermal-property project lives in related/openpoly/.

Open the extracted Dielectric-Inverse folder directly. In the agent panel type /start-research. If unavailable, paste the following.

> Read AGENTS.md, README.md, HANDOFF.md and docs/PLAN.md. Follow .windsurf/workflows/start-research.md. Work only on the first milestone. Explain each scientific decision in plain English so I can defend it in a PhD interview.

## Manual setup on a Mac
In the integrated terminal run `bash setup.sh`. Use Python 3.12. If unavailable, install the macOS universal2 installer from https://www.python.org/downloads/macos/ or use an existing Homebrew installation with `brew install python@3.12`. Reopen the terminal. No administrator privileges are needed for the project environment. The first run downloads Python dependencies. Choose .venv/bin/python as your interpreter.

After setup, open results/overview.png, read docs/PLAN.md and compare the raw curves with the smooth simulated model. The preview uses a single position per polymer. It cannot establish repeatability. For later runs use `source .venv/bin/activate` and `python run.py`. Keep reference/ unchanged.
