"""Isolated service so PICRUSt2 does not change the R analysis environment."""
from fastapi import FastAPI
from routes.microbiome.fastapi_microbiome_functional import router

app = FastAPI(title='PICRUSt2 Functional Prediction')
app.include_router(router, prefix='/api')
