# Image for the many-thread measurements (benchmarks/results/many-threads-epyc9654.md):
# GCC 13, upstream cRacklet 64520a3 and this fork, both built with the
# benchmark cases, plus numactl, hwloc and perf.
#
#   docker build --network host --build-arg FORK_COMMIT=<commit> -t many-threads-bench benchmarks/many_threads
#
# For the GCC 11 variant use BASE=ubuntu:22.04 and ROLE=gcc11 (fork only, with tests).
# On a host that must not keep a build cache, start a container from the base
# image instead, pipe image_setup.sh into it (bash -s <role> <commit>) and
# docker commit the container; that is how the published numbers were made.
ARG BASE=ubuntu:24.04
FROM ${BASE}
ARG ROLE=bench
ARG FORK_COMMIT=main
COPY image_setup.sh /usr/local/bin/image_setup.sh
RUN bash /usr/local/bin/image_setup.sh "${ROLE}" "${FORK_COMMIT}"
