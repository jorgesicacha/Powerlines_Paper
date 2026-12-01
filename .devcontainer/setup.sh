#!/usr/bin/env bash
set -e

# Fix ownership on persistent volumes (created as root on first run)
sudo chown -R vscode:vscode "$HOME/R" "$HOME/.npm-global" "$HOME/.claude" 2>/dev/null || true

# R user library dir
mkdir -p "$HOME/R/library"

# INLA's binaries are installed by root with owner-only execute permission;
# make them executable for the vscode user (otherwise inla() fails with
# "inla.mkl.run: Permission denied")
INLA_BIN=$(Rscript -e 'cat(system.file("bin", package = "INLA"))' 2>/dev/null || true)
if [ -n "$INLA_BIN" ]; then
    sudo find "$INLA_BIN" -type f -perm -u+x -exec chmod a+rx {} + || true
fi

# npm global dir
mkdir -p "$HOME/.npm-global"
npm config set prefix "$HOME/.npm-global"
export PATH="$HOME/.npm-global/bin:$HOME/.local/bin:$PATH"

# Claude Code
if ! command -v claude >/dev/null 2>&1; then
    curl -fsSL https://claude.ai/install.sh | bash
fi

# Persist PATH for future shell sessions
grep -q '.npm-global/bin' "$HOME/.bashrc" 2>/dev/null \
    || echo 'export PATH="$HOME/.npm-global/bin:$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
