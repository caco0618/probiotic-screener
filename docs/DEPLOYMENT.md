# Deployment Guide / 部署指南

**Deployment Options for LAB Probiotic Screener v3.0**  
**LAB 益生菌智能筛选系统 v3.0 部署选项**

---

## Local Installation / 本地安装

### Prerequisites / 前提条件

- Python 3.8 or higher / Python 3.8 或更高版本
- pip package manager / pip 包管理器
- 4 GB RAM minimum (8 GB recommended) / 最少 4 GB 内存（推荐 8 GB）
- 2 GB disk space / 2 GB 磁盘空间

### Installation Steps / 安装步骤

```bash
# 1. Clone repository / 克隆仓库
git clone https://github.com/caco0618/probiotic-screener.git
cd probiotic-screener

# 2. Create virtual environment (recommended) / 创建虚拟环境（推荐）
python3 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# 3. Install dependencies / 安装依赖
pip install -r requirements.txt

# 4. Install as editable package / 作为可编辑包安装
pip install -e .

# 5. Verify installation / 验证安装
probiotic-screener --help
```

### Running the Web UI / 运行 Web 界面

```bash
streamlit run app.py
```

Open browser at `http://localhost:8501`  
在浏览器中打开 `http://localhost:8501`

---

## Docker Deployment / Docker 部署

### Dockerfile

Create a `Dockerfile` in the repository root:  
在仓库根目录创建 `Dockerfile`：

```dockerfile
FROM python:3.10-slim

# Set working directory / 设置工作目录
WORKDIR /app

# Install system dependencies / 安装系统依赖
RUN apt-get update && apt-get install -y \
    build-essential \
    curl \
    && rm -rf /var/lib/apt/lists/*

# Copy requirements / 复制依赖文件
COPY requirements.txt .

# Install Python dependencies / 安装 Python 依赖
RUN pip install --no-cache-dir -r requirements.txt

# Copy application code / 复制应用代码
COPY . .

# Install package / 安装包
RUN pip install -e .

# Expose Streamlit port / 暴露 Streamlit 端口
EXPOSE 8501

# Health check / 健康检查
HEALTHCHECK CMD curl --fail http://localhost:8501/_stcore/health || exit 1

# Run Streamlit app / 运行 Streamlit 应用
CMD ["streamlit", "run", "app.py", "--server.port=8501", "--server.address=0.0.0.0"]
```

### Build and Run / 构建和运行

```bash
# Build Docker image / 构建 Docker 镜像
docker build -t probiotic-screener:v3.0 .

# Run container / 运行容器
docker run -p 8501:8501 probiotic-screener:v3.0

# Run with volume mount (for persistent data) / 使用卷挂载运行（持久化数据）
docker run -p 8501:8501 \
    -v $(pwd)/data:/app/data \
    -v $(pwd)/output:/app/output \
    probiotic-screener:v3.0
```

### Docker Compose

Create `docker-compose.yml`:  
创建 `docker-compose.yml`：

```yaml
version: '3.8'

services:
  probiotic-screener:
    build: .
    ports:
      - "8501:8501"
    volumes:
      - ./data:/app/data
      - ./output:/app/output
    environment:
      - MODEL_DIR=/app/models/v2
      - LOG_LEVEL=INFO
    restart: unless-stopped
```

Run with:  
运行：

```bash
docker-compose up -d
```

---

## Cloud Deployment / 云部署

### Streamlit Cloud

1. **Push to GitHub** / **推送到 GitHub**
   ```bash
   git push origin main
   ```

2. **Deploy on Streamlit Cloud** / **在 Streamlit Cloud 上部署**
   - Go to [share.streamlit.io](https://share.streamlit.io)
   - Connect your GitHub repository / 连接你的 GitHub 仓库
   - Select `app.py` as the main file / 选择 `app.py` 作为主文件
   - Click "Deploy" / 点击"部署"

3. **Configure Secrets** / **配置密钥**
   
   Create `.streamlit/secrets.toml`:  
   创建 `.streamlit/secrets.toml`：
   
   ```toml
   [general]
   MODEL_DIR = "models/v2"
   LOG_LEVEL = "INFO"
   ```

### AWS EC2

```bash
# 1. Launch EC2 instance (Ubuntu 22.04, t2.medium) / 启动 EC2 实例
# 2. SSH into instance / SSH 连接实例
ssh -i your-key.pem ubuntu@your-ec2-ip

# 3. Install dependencies / 安装依赖
sudo apt update
sudo apt install -y python3-pip git

# 4. Clone and install / 克隆和安装
git clone https://github.com/caco0618/probiotic-screener.git
cd probiotic-screener
pip3 install -r requirements.txt
pip3 install -e .

# 5. Run with nohup / 使用 nohup 运行
nohup streamlit run app.py --server.port=8501 --server.address=0.0.0.0 &

# 6. Configure security group to allow port 8501 / 配置安全组允许端口 8501
```

### Google Cloud Run

```bash
# 1. Build and push to Google Container Registry / 构建并推送到 Google 容器注册表
gcloud builds submit --tag gcr.io/YOUR_PROJECT_ID/probiotic-screener

# 2. Deploy to Cloud Run / 部署到 Cloud Run
gcloud run deploy probiotic-screener \
    --image gcr.io/YOUR_PROJECT_ID/probiotic-screener \
    --platform managed \
    --region us-central1 \
    --allow-unauthenticated \
    --memory 2Gi \
    --cpu 2
```

---

## Environment Variables / 环境变量

| Variable / 变量 | Description / 描述                  | Default / 默认值 |
| --------------- | ----------------------------------- | ---------------- |
| `MODEL_DIR`     | Path to trained models / 训练模型路径 | `models/v2`      |
| `LOG_LEVEL`     | Logging level / 日志级别             | `INFO`           |
| `MAX_UPLOAD_SIZE` | Max file upload size (MB) / 最大上传文件大小 | `50`             |
| `CACHE_DIR`     | Cache directory / 缓存目录           | `.cache`         |

**Set environment variables** / **设置环境变量**:

```bash
# Linux/Mac
export MODEL_DIR=/path/to/models
export LOG_LEVEL=DEBUG

# Windows
set MODEL_DIR=C:\path\to\models
set LOG_LEVEL=DEBUG
```

---

## Performance Tuning / 性能调优

### Memory Optimization / 内存优化

```python
# In app.py, add caching / 在 app.py 中添加缓存
@st.cache_resource
def load_models():
    # Load models once and cache / 加载模型一次并缓存
    ...
```

### Parallel Processing / 并行处理

```python
# For batch predictions / 批量预测
from multiprocessing import Pool

def predict_parallel(fasta_files, n_workers=4):
    with Pool(n_workers) as pool:
        results = pool.map(predict, fasta_files)
    return results
```

### GPU Acceleration / GPU 加速

```bash
# Install GPU-enabled XGBoost / 安装支持 GPU 的 XGBoost
pip install xgboost[gpu]

# Use GPU in training / 在训练中使用 GPU
clf = xgb.XGBClassifier(tree_method='gpu_hist', gpu_id=0)
```

---

## Monitoring and Logging / 监控和日志

### Enable Logging / 启用日志

```python
# In app.py / 在 app.py 中
import logging

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('app.log'),
        logging.StreamHandler()
    ]
)
```

### Health Check Endpoint / 健康检查端点

```python
# Add to app.py / 添加到 app.py
import streamlit as st

if st.sidebar.button("Health Check"):
    st.success("✅ System is healthy")
    st.json({
        "status": "ok",
        "models_loaded": models_available(),
        "version": "3.0.0"
    })
```

---

## Security Best Practices / 安全最佳实践

1. **Use HTTPS** / **使用 HTTPS**
   ```bash
   streamlit run app.py --server.enableCORS=false --server.enableXsrfProtection=true
   ```

2. **Limit file upload size** / **限制文件上传大小**
   ```python
   # In app.py
   MAX_FILE_SIZE = 50 * 1024 * 1024  # 50 MB
   if uploaded_file.size > MAX_FILE_SIZE:
       st.error("File too large")
   ```

3. **Sanitize inputs** / **清理输入**
   ```python
   import re
   
   def sanitize_filename(filename):
       return re.sub(r'[^a-zA-Z0-9._-]', '', filename)
   ```

4. **Use secrets management** / **使用密钥管理**
   - Never commit `.streamlit/secrets.toml` to Git / 永远不要将 `.streamlit/secrets.toml` 提交到 Git
   - Use environment variables for sensitive data / 对敏感数据使用环境变量

---

## Troubleshooting / 故障排除

### Common Issues / 常见问题

**1. ModuleNotFoundError**

```bash
# Solution: Reinstall dependencies / 解决方案：重新安装依赖
pip install -r requirements.txt --force-reinstall
```

**2. Model files not found**

```bash
# Solution: Check MODEL_DIR / 解决方案：检查 MODEL_DIR
export MODEL_DIR=/correct/path/to/models
```

**3. Out of memory**

```bash
# Solution: Increase Docker memory limit / 解决方案：增加 Docker 内存限制
docker run -m 4g -p 8501:8501 probiotic-screener:v3.0
```

**4. Streamlit port already in use**

```bash
# Solution: Use different port / 解决方案：使用不同端口
streamlit run app.py --server.port=8502
```

---

## Backup and Recovery / 备份和恢复

### Backup Models / 备份模型

```bash
# Backup trained models / 备份训练模型
tar -czf models_backup_$(date +%Y%m%d).tar.gz models/

# Restore models / 恢复模型
tar -xzf models_backup_20241201.tar.gz
```

### Backup Data / 备份数据

```bash
# Backup user data / 备份用户数据
rsync -av data/ backup/data/
rsync -av output/ backup/output/
```

---

## See Also / 另见

- [Model Architecture](MODEL_ARCHITECTURE.md)
- [API Reference](API_REFERENCE.md)
- [Training Guide](TRAINING_GUIDE.md)
