FROM --platform=linux/amd64 mcr.microsoft.com/devcontainers/base:jammy

ARG PIXI_VERSION=v0.61.0
ARG PIXI_SHA256_X86_64=e880a00d9b71380a3f62b2f179eeb09c237df2568257ab6e379de7e53776c958
ARG PIXI_SHA256_AARCH64=c13fc8db76c73083680d4d7d5053cf714174accdfc6fe6fc1c65b684a050c5fd

RUN arch="$(uname -m)" \
    && case "$arch" in \
         x86_64) expected_sha="$PIXI_SHA256_X86_64" ;; \
         aarch64) expected_sha="$PIXI_SHA256_AARCH64" ;; \
         *) echo "Unsupported architecture: $arch" >&2; exit 1 ;; \
       esac \
    && curl -L -o /usr/local/bin/pixi -fsSL --compressed "https://github.com/prefix-dev/pixi/releases/download/${PIXI_VERSION}/pixi-${arch}-unknown-linux-musl" \
    && echo "${expected_sha}  /usr/local/bin/pixi" | sha256sum -c - \
    && chmod +x /usr/local/bin/pixi \
    && pixi info

# set some user and workdir settings to work nicely with vscode
USER vscode
WORKDIR /home/vscode

RUN echo 'eval "$(pixi completion -s bash)"' >> /home/vscode/.bashrc
