FROM python:3.12.3-slim
WORKDIR /repo
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY . /repo
CMD ["sh","-c","python3 scripts/verify.py && python3 -m unittest discover -s tests"]
