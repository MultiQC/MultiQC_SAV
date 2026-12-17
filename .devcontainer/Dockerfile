FROM --platform=linux/amd64 mcr.microsoft.com/devcontainers/base:jammy

ARG PIXI_VERSION=v0.87.0
ARG PIXI_SHA256_X86_64=51d801ebdaec6e04d8f3c50bc1d011b3781124314d9847ad46ce84034d9f4723
ARG PIXI_SHA256_AARCH64=39a8fd90434903cf8f6cdab1542129054071e9879eec0e88223c91fcc2f13ec0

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
