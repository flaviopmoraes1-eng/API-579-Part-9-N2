from pypdf import PdfReader
import os

def save_uploaded_pdf(uploaded_file, dest_folder="uploaded_pdfs"):
    os.makedirs(dest_folder, exist_ok=True)
    path = os.path.join(dest_folder, uploaded_file.name.replace(' ', '_'))
    with open(path, "wb") as f:
        f.write(uploaded_file.getbuffer())
    return path

def extract_text_from_pdf(path):
    reader = PdfReader(path)
    pages = [p.extract_text() or "" for p in reader.pages]
    return "\n".join(pages)
