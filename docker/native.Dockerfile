FROM ubuntu:24.04 AS build
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    g++ make cmake pkg-config libboost-dev libhts-dev samtools bcftools python3
WORKDIR /src
COPY CMakeLists.txt .
COPY src src
COPY tests tests
ARG NEEDLESTACK_DEV_BUILD
RUN cmake -S . -B /build -DCMAKE_BUILD_TYPE=Release \
        ${NEEDLESTACK_DEV_BUILD:+-DNEEDLESTACK_DEV_BUILD=$NEEDLESTACK_DEV_BUILD} && \
    cmake --build /build -j2 && ctest --test-dir /build --output-on-failure && \
    cmake --install /build --prefix /install --strip

FROM ubuntu:24.04
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    libhts3t64 bcftools && rm -rf /var/lib/apt/lists/*
COPY --from=build /install/bin/needlestack /usr/local/bin/
COPY LICENSE.txt /usr/local/share/doc/needlestack/
CMD ["needlestack", "--help"]
