FROM python:3.11-slim

RUN apt-get update -qq && apt-get install -y -qq \
    build-essential zlib1g-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev default-jre wget unzip \
    samtools bcftools tabix bwa >/dev/null

RUN wget -q https://github.com/broadinstitute/gatk/releases/download/4.7.0.0/gatk-4.7.0.0.zip && \
    unzip -q gatk-4.7.0.0.zip && \
    mv gatk-4.7.0.0/gatk /usr/local/bin/ && \
    mv gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar /usr/local/bin/ && \
    rm -rf gatk-4.7.0.0*

RUN DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-upgrade \
    --no-install-recommends xvfb xauth >/dev/null

ARG IGV_VERSION=2.19.9
RUN mkdir -p /opt/igv && \
    wget -q "https://data.broadinstitute.org/igv/projects/downloads/2.19/IGV_Linux_${IGV_VERSION}_WithJava.zip" \
      -O /tmp/igv.zip && \
    unzip -q /tmp/igv.zip -d /opt/igv && \
    test -x "/opt/igv/IGV_Linux_${IGV_VERSION}/igv.sh" && \
    chmod +x "/opt/igv/IGV_Linux_${IGV_VERSION}/igv.sh" && \
    ln -s "/opt/igv/IGV_Linux_${IGV_VERSION}" /opt/igv/current && \
    rm /tmp/igv.zip
ENV SEQERR_IGV_HOME=/opt/igv/current
ENV PYTHONUNBUFFERED=1

WORKDIR /app
COPY requirements.txt requirements-dev.txt ./
RUN pip install -r requirements-dev.txt --break-system-packages -q
