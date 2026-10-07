from fastapi import FastAPI, UploadFile, File, WebSocket, WebSocketDisconnect
from fastapi.middleware.cors import CORSMiddleware
from typing import List, Generator
import asyncio
import json
from services.vcf_processor import process_vcf
from schemas import ProgressUpdate

app = FastAPI()

# CORS
app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:3000"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# WebSocket manager
class ConnectionManager:
    def __init__(self):
        self.active_connections: List[WebSocket] = []

    async def connect(self, websocket: WebSocket):
        await websocket.accept()
        self.active_connections.append(websocket)

    def disconnect(self, websocket: WebSocket):
        self.active_connections.remove(websocket)

    async def send_progress(self, message: str):
        for connection in self.active_connections:
            await connection.send_text(message)

manager = ConnectionManager()

# Routes
@app.post("/upload-vcf/")
async def upload_vcf(file: UploadFile = File(...)):
    vcf_path = f"../data/{file.filename}"
    with open(vcf_path, "wb") as f:
        f.write(await file.read())
    asyncio.create_task(process_and_notify(vcf_path))
    return {"status": "Processing started"}

async def process_and_notify(vcf_path: str):
    progress_updates = process_vcf(vcf_path)
    for update in progress_updates:
        await manager.send_progress(json.dumps(update.model_dump()))

@app.websocket("/ws/progress/")
async def websocket_progress(websocket: WebSocket):
    await manager.connect(websocket)
    try:
        while True:
            await websocket.receive_text()
    except WebSocketDisconnect:
        manager.disconnect(websocket)

@app.get("/variants/{variant_id}/literature")
async def get_literature(variant_id: str):
    from services.literature import search_literature
    literature = await search_literature(variant_id)
    return {"literature": literature}