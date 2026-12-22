FROM python:3.12-slim
WORKDIR /app
ENV MPLCONFIGDIR=/tmp/matplotlib OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
COPY . .
RUN pip install --no-cache-dir .
ENTRYPOINT ["python", "-m", "insar_lab"]
CMD ["--help"]
