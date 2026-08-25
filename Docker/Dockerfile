FROM continuumio/miniconda3:latest

ARG IMGT_HLA_VERSION=""
ARG ARCASHLA_REF_DIR=/opt/arcashla-ref
ENV ARCASHLA_REF_DIR=${ARCASHLA_REF_DIR}

# Install Git LFS
RUN apt-get update && \
    apt-get install -y git curl pigz && \
    rm -rf /var/lib/apt/lists/*
RUN curl -s https://packagecloud.io/install/repositories/github/git-lfs/script.deb.sh | bash
RUN apt-get update && \
    apt-get install -y git-lfs && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /app/arcasHLA
COPY . /app/arcasHLA

RUN conda env create -f environment.yml
RUN echo "source activate arcas-hla" > ~/.bashrc
ENV PATH /app/arcasHLA:/opt/conda/envs/arcas-hla/bin:$PATH

RUN if [ -n "${IMGT_HLA_VERSION}" ]; then \
        git clone --depth 1 --branch "${IMGT_HLA_VERSION}" \
            https://github.com/ANHIG/IMGTHLA.git /opt/imgt-hla && \
        ./arcasHLA reference build \
            --imgt /opt/imgt-hla \
            --outdir "${ARCASHLA_REF_DIR}" \
            --version "${IMGT_HLA_VERSION}"; \
    fi
