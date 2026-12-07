FROM python:3.11-slim
WORKDIR /app
ENV PYTHONUNBUFFERED=1 PIP_NO_CACHE_DIR=1 MPLBACKEND=Agg
COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
EXPOSE 8501
HEALTHCHECK --interval=30s --timeout=10s --start-period=60s CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8501/civl507/_stcore/health',timeout=5)" || exit 1
CMD ["python","-m","streamlit","run","streamlit_app.py","--server.address=0.0.0.0","--server.port=8501","--server.headless=true","--server.baseUrlPath=civl507"]
