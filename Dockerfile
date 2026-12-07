FROM rust:1-bookworm AS builder

# cmake: zlib-ng, pulled in through mzpeak_prototyping's mzdata default features
RUN apt-get update && apt-get install -y --no-install-recommends cmake && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY Cargo.toml Cargo.lock ./
COPY src/ src/

RUN cargo build --release

# Runtime stage
FROM debian:bookworm-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    ca-certificates \
    && wget https://packages.microsoft.com/config/debian/12/packages-microsoft-prod.deb -O packages-microsoft-prod.deb \
    && dpkg -i packages-microsoft-prod.deb \
    && rm packages-microsoft-prod.deb \
    && apt-get update && apt-get install -y --no-install-recommends dotnet-runtime-8.0 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /app/target/release/mzdata-converter /usr/local/bin/
COPY libs/libtimsdata.so /usr/local/lib/
RUN ldconfig

ENTRYPOINT ["mzdata-converter"]
