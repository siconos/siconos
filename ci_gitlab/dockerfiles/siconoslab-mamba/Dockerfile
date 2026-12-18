# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0

ARG REGISTRY=gricad-registry.univ-grenoble-alpes.fr
ARG PROJECT=nonsmooth/siconos
ARG DEFAULT_IMAGE=sources/opencascade
ARG IMAGENAME=$REGISTRY/$PROJECT/$DEFAULT_IMAGE
FROM $IMAGENAME AS siconoslab
ENV SHELL /bin/bash
ENV PATH /opt/conda/bin:$PATH
ARG BUILD_DIR=build
ARG MAMBA_DOCKERFILE_ACTIVATE=1  # (otherwise python, cmake ... will not be found)
RUN cmake --install $BUILD_DIR
# install Siconos. Assume a previous built in $BUILD_DIR
RUN siconos --info
# Clone Siconos examples
ARG EXAMPLES_BRANCH_NAME=main
RUN git clone https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials.git \
    && cd siconos-tutorials \
    && BRANCH="${EXAMPLES_BRANCH_NAME:-main}" \
    && if git ls-remote --exit-code --heads origin "$BRANCH" >/dev/null 2>&1; then \
    git switch "$BRANCH"; \
    else \
    echo "No '$BRANCH', use main"; \
    git switch main; \
    fi


ENV JUPYTER_PORT=8888
ENV JUPYTER_ENABLE_LAB yes
EXPOSE $JUPYTER_PORT
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "/opt/conda/bin/jupyter", "lab","--ip=0.0.0.0","--allow-root", "--no-browser"]
# WORKDIR /home/mambauser
