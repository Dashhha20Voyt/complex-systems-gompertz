"""Check our Lean source using the official Lean web LSP, saving all responses."""
import json
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "deps"))
import websocket

source_path = pathlib.Path(sys.argv[1]).resolve()
source = source_path.read_text(encoding="utf-8")
uri = "file:///MathlibDemo/FirstPassageGompertz.lean"
ws = websocket.create_connection(
    "wss://live.lean-lang.org/websocket/MathlibDemo", timeout=20,
    origin="https://live.lean-lang.org")
messages = []

def send(method, params, ident=None):
    obj = {"jsonrpc": "2.0", "method": method, "params": params}
    if ident is not None:
        obj["id"] = ident
    ws.send(json.dumps(obj))

try:
    send("initialize", {"processId": None, "rootUri": "file:///MathlibDemo",
                       "capabilities": {}, "initializationOptions": {}}, 1)
    while True:
        msg = json.loads(ws.recv())
        messages.append(msg)
        if msg.get("id") == 1:
            print("INITIALIZED", json.dumps(msg.get("result", {}).get("serverInfo", {})))
            break
    send("initialized", {})
    send("textDocument/didOpen", {"textDocument": {"uri": uri, "languageId": "lean4",
                                                "version": 1, "text": source}})
    send("textDocument/hover", {"textDocument": {"uri": uri},
                               "position": {"line": len(source.splitlines()) - 1,
                                            "character": 8}}, 2)
    started = time.monotonic()
    while time.monotonic() - started < 110:
        msg = json.loads(ws.recv())
        messages.append(msg)
        if msg.get("method") == "textDocument/publishDiagnostics":
            for d in msg["params"]["diagnostics"]:
                print(json.dumps(d, ensure_ascii=True), flush=True)
        if msg.get("id") == 2:
            print("FINAL_HOVER", json.dumps(msg, ensure_ascii=True), flush=True)
            break
    else:
        raise RuntimeError("Lean did not complete before the bounded check timeout")
finally:
    ws.close()
    log_path = source_path.with_suffix(".verification.json")
    log_path.write_text(json.dumps({"source": str(source_path), "messages": messages},
                                   ensure_ascii=False, indent=2), encoding="utf-8")
    print("LOG", str(log_path))
