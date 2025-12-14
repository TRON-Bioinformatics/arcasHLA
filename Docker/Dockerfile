FROM condaforge/miniforge3:latest

WORKDIR /app

RUN git clone https://github.com/RabadanLab/arcasHLA.git
RUN mamba env create -f /app/arcasHLA/environment.conda-lock.yml
RUN echo "source activate arcas-hla" > ~/.bashrc
ENV PATH /opt/conda/envs/arcas-hla/bin:$PATH
