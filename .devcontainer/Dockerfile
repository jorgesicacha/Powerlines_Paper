FROM rocker/geospatial:4.4

# Rename rocker's rstudio user (UID 1000) → vscode for Dev Containers compatibility.
# Keeps UID 1000 so --userns=keep-id maps correctly to the WSL host user.
RUN usermod -l vscode rstudio \
    && groupmod -n vscode rstudio \
    && usermod -d /home/vscode -m vscode \
    && echo "vscode ALL=(root) NOPASSWD:ALL" > /etc/sudoers.d/vscode \
    && chmod 0440 /etc/sudoers.d/vscode

# Node.js 22 for Claude Code
RUN curl -fsSL https://deb.nodesource.com/setup_22.x | bash - \
    && apt-get install -y --no-install-recommends nodejs \
    && rm -rf /var/lib/apt/lists/*

# R packages (cached layer — edit install_packages.R to add more)
COPY install_packages.R /tmp/install_packages.R
RUN Rscript /tmp/install_packages.R

# Mount point for the powerlines-claude volume. Creating it here, owned by
# vscode, makes Docker initialise the new volume with that ownership (a volume
# mounted on a path missing from the image comes up root-owned). Kept as the
# last layer so the cached R-package layer above is reused.
RUN mkdir -p /home/vscode/.claude && chown vscode:vscode /home/vscode/.claude
