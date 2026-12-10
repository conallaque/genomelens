# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local-only inference gate: any model the local Ollama daemon reports as installed on this machine, and nothing that could leave it.

History: from 2026-09-28 the gate held ONE model pinned by digest, which refused a perfectly local model by its name. From 2026-10-04 it
verifies whichever model is asked for against the daemon's own record of it. What did not change, and what these tests pin: a model NAME
alone never establishes local execution (a local daemon forwards `*-cloud` models, and a local alias of a cloud model has an innocent name),
the endpoint must be loopback, a daemon that cannot be asked fails closed, and every mode goes through the same gate.

Uses recorded daemon tag entries shaped like the daemon's real /api/tags output; no model is called and nothing is sent.
"""
import pytest

from core import local_model_gate as G

GB = 1_000_000_000


def tag(name, size, digest="a" * 64, **extra):
    return {"name": name, "model": name, "size": size, "digest": digest,
            "details": {"parameter_size": "14.8B", "quantization_level": "Q4_K_M"}, **extra}


GPT_OSS = tag("gpt-oss:20b", 13_793_441_244, "17052f91a42e97930aa6e28a6c6c06a983e6a58dbb00434885a0cf5313e376f7")
QWEN_ABLIT = tag("richardyoung/qwen3-14b-abliterated:latest", 9_000_000_000, "3d1f74f132" + "0" * 54)
LLAMA = tag("llama3.2:3b", 2_019_393_189, "a80c4f17ac" + "0" * 54)
HF = tag("hf.co/QuantFactory/MN-Violet-Lotus-12B-GGUF:Q4_K_M", 7_480_000_000, "5dad0526ed" + "0" * 54)
CLOUD = {"name": "gpt-oss:120b-cloud", "model": "gpt-oss:120b-cloud", "remote_model": "gpt-oss:120b",
         "remote_host": "https://ollama.com:443", "size": 384,
         "digest": "569662207105c69bb0eca2f79a3fdf8691ad6301def477a5ec66f8e8bae237e3"}
DAEMON = [GPT_OSS, QWEN_ABLIT, LLAMA, HF, CLOUD]


# ── several local models are accepted ────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("asked", ["gpt-oss:20b", "richardyoung/qwen3-14b-abliterated", "richardyoung/qwen3-14b-abliterated:latest",
                                   "llama3.2:3b", "hf.co/QuantFactory/MN-Violet-Lotus-12B-GGUF:Q4_K_M", "RichardYoung/Qwen3-14B-Abliterated"])
def test_any_model_the_daemon_reports_as_installed_locally_passes(asked):
    got = G.verify_local_model(asked, tags=DAEMON)
    assert got["size"] >= G.MIN_LOCAL_BYTES and got["endpoint"] == "http://127.0.0.1:11434"


def test_the_verification_record_names_the_weights_it_found():
    got = G.verify_local_model("richardyoung/qwen3-14b-abliterated", tags=DAEMON)
    assert got["model"] == "richardyoung/qwen3-14b-abliterated:latest" and got["digest"].startswith("3d1f74f132")
    assert got["parameter_size"] == "14.8B" and got["quantization"] == "Q4_K_M"


def test_every_installed_local_model_is_listed_and_the_cloud_one_is_not():
    names = {m["model"] for m in G.installed_local_models(DAEMON)}
    assert names == {"gpt-oss:20b", "richardyoung/qwen3-14b-abliterated:latest", "llama3.2:3b",
                     "hf.co/QuantFactory/MN-Violet-Lotus-12B-GGUF:Q4_K_M"}


def test_the_gate_no_longer_holds_a_fixed_list_of_allowed_models():
    assert not hasattr(G, "LOCAL_MODELS"), "a fixed list would put the single-model allowlist back"


# ── remote inference stays rejected ──────────────────────────────────────────────────────────────────────────────────
def test_a_cloud_model_is_refused_by_name_and_by_the_daemon_record():
    with pytest.raises(G.NonLocalInference, match="cloud model by name"):
        G.verify_local_model("gpt-oss:120b-cloud", tags=DAEMON)
    with pytest.raises(G.NonLocalInference):
        G.verify_local_model("gpt-oss:120b-cloud", tags=[CLOUD])


def test_a_name_alone_never_establishes_local_execution():
    """A local ALIAS of a cloud model carries an innocent name; the daemon's record says it is remote."""
    alias = dict(CLOUD, name="my-local-model:latest", model="my-local-model:latest")
    with pytest.raises(G.NonLocalInference, match="served remotely"):
        G.verify_local_model("my-local-model", tags=[alias])
    # the same name with a remote field but a large size is still refused: the remote field alone decides
    with pytest.raises(G.NonLocalInference, match="served remotely"):
        G.verify_local_model("my-local-model", tags=[dict(alias, size=9 * GB)])
    # an innocent name with nothing behind it is not installed, so it is not local either
    with pytest.raises(G.NonLocalInference, match="not installed"):
        G.verify_local_model("totally-local-model", tags=DAEMON)


def test_a_manifest_sized_record_without_remote_fields_is_refused():
    with pytest.raises(G.NonLocalInference, match="manifest"):
        G.verify_local_model("stub:latest", tags=[tag("stub:latest", 384)])


def test_an_uninstalled_model_and_an_empty_name_are_refused():
    with pytest.raises(G.NonLocalInference, match="not installed"):
        G.verify_local_model("qwen3:14b", tags=DAEMON)
    with pytest.raises(G.NonLocalInference, match="no model name"):
        G.verify_local_model("  ", tags=DAEMON)


@pytest.mark.parametrize("var", ["OLLAMA_HOST", "GENOMELENS_MODEL_ENDPOINT"])
def test_a_non_loopback_host_in_the_environment_is_refused(monkeypatch, var):
    monkeypatch.setenv(var, "https://ollama.com")
    with pytest.raises(G.NonLocalInference, match="loopback"):
        G.check_endpoint("http://localhost:11434")
    monkeypatch.setenv(var, "127.0.0.1:11434")
    G.check_endpoint("http://localhost:11434")


def test_a_non_loopback_endpoint_argument_is_refused():
    with pytest.raises(G.NonLocalInference):
        G.check_endpoint("http://10.0.0.5:11434/api/chat")
    G.check_endpoint("http://127.0.0.1:11434/api/chat")
    with pytest.raises(G.NonLocalInference):
        G.enforce_local("gpt-oss:20b", "https://ollama.com/api/chat", tags=DAEMON)


def test_the_gate_fails_closed_when_the_daemon_cannot_be_asked(monkeypatch):
    def down(*a, **k):
        raise OSError("connection refused")
    monkeypatch.setattr(G, "daemon_tags", down)
    with pytest.raises(G.NonLocalInference, match="could not confirm"):
        G.verify_local_model("gpt-oss:20b")


@pytest.mark.parametrize("mode", ["public_benchmark", "synthetic_test", "personal_local"])
def test_every_mode_goes_through_the_gate_and_every_mode_accepts_a_local_model(monkeypatch, mode):
    from core import privacy_mode as pm
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: DAEMON)
    with pytest.raises(pm.PrivacyViolation):
        pm.enforce_inference_allowed("gpt-oss:120b-cloud", "http://localhost:11434", mode=mode)
    for ok in ("gpt-oss:20b", "richardyoung/qwen3-14b-abliterated", "llama3.2:3b"):
        pm.enforce_inference_allowed(ok, "http://localhost:11434", mode=mode)             # returns normally
    with pytest.raises(pm.PrivacyViolation):
        pm.enforce_inference_allowed("gpt-oss:20b", "https://ollama.com/api/chat", mode=mode)


# ── preflight: one clear error, before anything is processed ────────────────────────────────────────────────────────────
def test_preflight_returns_the_record_of_the_weights_it_verified():
    got = G.preflight("richardyoung/qwen3-14b-abliterated", tags=DAEMON)
    assert got["model"].startswith("richardyoung/qwen3-14b-abliterated") and got["size"] == 9_000_000_000


def test_preflight_refuses_a_missing_model_in_one_message_that_says_what_to_do():
    with pytest.raises(G.LocalModelUnavailable) as ei:
        G.preflight("qwen3:14b", tags=DAEMON)
    msg = str(ei.value)
    assert "not installed" in msg and "Installed local models:" in msg and "--model" in msg
    assert "richardyoung/qwen3-14b-abliterated" in msg and "gpt-oss:120b-cloud" not in msg      # local models listed, never the cloud one
    assert "\n" not in msg and "Traceback" not in msg and "stopped before any input was read" in msg


def test_preflight_refuses_a_cloud_model_and_says_nothing_was_sent():
    with pytest.raises(G.LocalModelUnavailable, match="cloud model") as ei:
        G.preflight("gpt-oss:120b-cloud", tags=DAEMON)
    assert "nothing was sent" in str(ei.value)


def test_preflight_reports_a_daemon_that_is_not_answering(monkeypatch):
    def down(*a, **k):
        raise OSError("[Errno 61] Connection refused")
    monkeypatch.setattr(G, "daemon_tags", down)
    with pytest.raises(G.LocalModelUnavailable) as ei:
        G.preflight("gpt-oss:20b")
    msg = str(ei.value)
    assert "not answering" in msg and "ollama serve" in msg and "--no-ai" in msg and "\n" not in msg


def test_preflight_refuses_a_remote_endpoint_before_asking_the_daemon(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("the daemon must not be asked about a remote endpoint")
    monkeypatch.setattr(G, "daemon_tags", boom)
    monkeypatch.setenv("OLLAMA_HOST", "https://ollama.com")
    with pytest.raises(G.LocalModelUnavailable, match="loopback"):
        G.preflight("gpt-oss:20b")


def test_preflight_with_no_local_model_installed_says_how_to_install_one():
    with pytest.raises(G.LocalModelUnavailable, match="ollama pull"):
        G.preflight("gpt-oss:20b", tags=[CLOUD])


# ── the pipeline stops before it reads any input ─────────────────────────────────────────────────────────────────────────
def _args(*extra):
    import cli
    return cli.build_parser().parse_args(["/nonexistent/genome.txt", *extra])


def _patch_run(monkeypatch, pipeline, name, value):
    """Replace `name` everywhere the run looks it up: the package, its shared module and every stage module."""
    import sys
    modules = {pipeline, pipeline.common, *(sys.modules[s.__module__] for s in pipeline._STAGES)}
    for module in modules:
        if hasattr(module, name):
            monkeypatch.setattr(module, name, value)


def _halt_if_input_is_read(monkeypatch):
    import pipeline

    class Read(Exception):
        pass

    def read(*a, **k):
        raise Read("the pipeline parsed the input")
    _patch_run(monkeypatch, pipeline, "parse_dna_file", read)
    return pipeline, Read


def test_a_failed_preflight_stops_the_run_before_any_input_is_parsed_with_one_error(monkeypatch):
    pipeline, Read = _halt_if_input_is_read(monkeypatch)
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: DAEMON)
    lines = []
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: lines.append(" ".join(map(str, a))))
    rc = pipeline.run_pipeline(_args("--model", "qwen3:14b"))
    assert rc == 2
    errors = [ln for ln in lines if ln.startswith("ERROR:")]
    assert len(errors) == 1 and "not installed" in errors[0] and "--model" in errors[0]


def test_a_cloud_model_stops_the_run_before_any_input_is_parsed(monkeypatch):
    pipeline, Read = _halt_if_input_is_read(monkeypatch)
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: DAEMON)
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: None)
    assert pipeline.run_pipeline(_args("--model", "gpt-oss:120b-cloud")) == 2


def test_a_dead_daemon_stops_the_run_before_any_input_is_parsed(monkeypatch):
    pipeline, Read = _halt_if_input_is_read(monkeypatch)

    def down(*a, **k):
        raise OSError("Connection refused")
    monkeypatch.setattr(G, "daemon_tags", down)
    lines = []
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: lines.append(" ".join(map(str, a))))
    assert pipeline.run_pipeline(_args("--model", "gpt-oss:20b")) == 2
    assert [ln for ln in lines if ln.startswith("ERROR:")] and "not answering" in " ".join(lines)


def test_a_verified_local_model_lets_the_run_proceed_to_reading_the_input(monkeypatch):
    pipeline, Read = _halt_if_input_is_read(monkeypatch)
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: DAEMON)
    lines = []
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: lines.append(" ".join(map(str, a))))
    with pytest.raises(Read):                                           # past the preflight, into the first read of the input
        pipeline.run_pipeline(_args("--model", "richardyoung/qwen3-14b-abliterated"))
    assert any("Local model verified" in ln and "richardyoung/qwen3-14b-abliterated" in ln for ln in lines)


def test_a_no_ai_run_needs_no_model_and_does_not_ask_the_daemon(monkeypatch):
    pipeline, Read = _halt_if_input_is_read(monkeypatch)

    def boom(*a, **k):
        raise AssertionError("a --no-ai run must not ask the daemon anything")
    monkeypatch.setattr(G, "daemon_tags", boom)
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: None)
    with pytest.raises(Read):
        pipeline.run_pipeline(_args("--no-ai", "--model", "qwen3:14b"))


# ── an OpenAI-compatible server on this machine (D3b, 2026-11-22) ─────────
#
# Decided by the coordinator on the project's delegation: accept such a server only when it names, through its own API,
# weights that exist on this machine (llama.cpp `/props` `model_path`, vLLM `/v1/models` `root`), and refuse anything
# else, failing closed. No server runs here: the two reads are injected and the weights are a small file, with the floor
# lowered to match.

SERVER = "http://127.0.0.1:8080"


@pytest.fixture()
def weights(tmp_path, monkeypatch):
    monkeypatch.setattr(G, "MIN_LOCAL_BYTES", 1_000)
    f = tmp_path / "model-Q4_K_M.gguf"
    f.write_bytes(b"\0" * 2_000)
    return f


def _server(routes: dict):
    """fetch(url) for a server answering `routes` ({path: body}); any other path is a 404."""
    calls = []

    def fetch(url):
        calls.append(url)
        path = url[len(SERVER):]
        return (200, routes[path]) if path in routes else (404, None)

    fetch.calls = calls
    return fetch


def _no_rpc(_endpoint):
    return ["/opt/llama.cpp/llama-server -m model.gguf --port 8080"]


def test_a_llama_cpp_server_naming_local_weights_is_accepted(weights):
    rec = G.verify_openai_compatible("any-name", SERVER, fetch=_server({"/props": {"model_path": str(weights)}}),
                                     listener_args=_no_rpc)
    assert rec["evidence"] == "llama.cpp /props model_path" and rec["size"] == 2_000
    assert rec["backend"] == "openai-compatible" and rec["rpc_check"] == "checked"


def test_a_vllm_server_naming_a_local_model_folder_is_accepted(tmp_path, monkeypatch):
    monkeypatch.setattr(G, "MIN_LOCAL_BYTES", 1_000)
    folder = tmp_path / "Llama-3-8B"
    folder.mkdir()
    (folder / "model-00001.safetensors").write_bytes(b"\0" * 1_500)
    (folder / "README.md").write_text("not weights " * 200)           # not counted toward the weights
    fetch = _server({"/v1/models": {"data": [{"id": "local-llama", "root": str(folder)}]}})
    rec = G.verify_openai_compatible("local-llama", SERVER, fetch=fetch, listener_args=_no_rpc)
    assert rec["evidence"] == "vLLM /v1/models root" and rec["size"] == 1_500


@pytest.mark.parametrize("label,models", [
    ("LM Studio: names no path", {"data": [{"id": "qwen2.5-7b-instruct", "object": "model", "owned_by": "organization_owner"}]}),
    ("a proxy: a cloud model's name, no path", {"data": [{"id": "gpt-4o", "object": "model", "owned_by": "openai"}]}),
    ("vLLM started from a hub name", {"data": [{"id": "meta-llama/Llama-3-8B", "root": "meta-llama/Llama-3-8B"}]}),
])
def test_a_server_that_names_no_local_weights_is_refused(weights, label, models):
    model = models["data"][0]["id"]
    with pytest.raises(G.NonLocalInference):
        G.verify_openai_compatible(model, SERVER, fetch=_server({"/v1/models": models}), listener_args=_no_rpc)


def test_a_model_the_server_does_not_serve_is_refused(weights):
    fetch = _server({"/v1/models": {"data": [{"id": "served", "root": str(weights)}]}})
    with pytest.raises(G.NonLocalInference, match="not among the models"):
        G.verify_openai_compatible("something-else", SERVER, fetch=fetch, listener_args=_no_rpc)


def test_a_file_too_small_to_be_weights_is_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(G, "MIN_LOCAL_BYTES", 1_000)
    tiny = tmp_path / "manifest.gguf"
    tiny.write_bytes(b"\0" * 300)
    with pytest.raises(G.NonLocalInference, match="not local weights"):
        G.verify_openai_compatible("m", SERVER, fetch=_server({"/props": {"model_path": str(tiny)}}),
                                   listener_args=_no_rpc)


def test_a_server_that_answers_neither_endpoint_is_refused(weights):
    with pytest.raises(G.NonLocalInference, match="neither"):
        G.verify_openai_compatible("m", SERVER, fetch=_server({}), listener_args=_no_rpc)


def test_a_non_loopback_server_is_refused_before_it_is_asked_anything(weights):
    fetch = _server({"/props": {"model_path": str(weights)}})
    with pytest.raises(G.NonLocalInference, match="not a loopback"):
        G.verify_openai_compatible("m", "http://192.168.1.20:8080", fetch=fetch, listener_args=_no_rpc)
    assert fetch.calls == []


def test_a_cloud_model_name_is_refused_before_the_server_is_asked(weights):
    fetch = _server({"/props": {"model_path": str(weights)}})
    with pytest.raises(G.NonLocalInference, match="cloud"):
        G.verify_openai_compatible("gpt-oss:120b-cloud", SERVER, fetch=fetch, listener_args=_no_rpc)
    assert fetch.calls == []


def test_rpc_offloading_is_refused_when_it_can_be_seen(weights):
    props = {"model_path": str(weights)}
    with pytest.raises(G.NonLocalInference, match="--rpc"):
        G.verify_openai_compatible("m", SERVER, fetch=_server({"/props": props}),
                                   listener_args=lambda _e: ["llama-server -m m.gguf --rpc 192.168.1.20:50052"])
    with pytest.raises(G.NonLocalInference, match="RPC"):
        G.verify_openai_compatible("m", SERVER, fetch=_server({"/props": {**props, "rpc_servers": ["10.0.0.2:50052"]}}),
                                   listener_args=_no_rpc)


def test_the_rpc_gap_is_recorded_when_the_process_cannot_be_read(weights):
    rec = G.verify_openai_compatible("m", SERVER, fetch=_server({"/props": {"model_path": str(weights)}}),
                                     listener_args=lambda _e: None)
    assert rec["rpc_check"] == "not_possible"


def test_the_backend_is_ollama_unless_named_and_an_unknown_one_fails_closed(monkeypatch):
    assert G.active_backend({}) == "ollama"
    assert G.active_backend({"GENOMELENS_MODEL_BACKEND": "openai-compatible"}) == "openai-compatible"
    with pytest.raises(G.NonLocalInference):
        G.active_backend({"GENOMELENS_MODEL_BACKEND": "openai"})
    monkeypatch.setenv("GENOMELENS_MODEL_BACKEND", "openai")
    with pytest.raises(G.LocalModelUnavailable):
        G.preflight("m", tags=DAEMON)


def test_the_openai_backend_needs_a_named_endpoint():
    with pytest.raises(G.NonLocalInference, match="GENOMELENS_MODEL_ENDPOINT"):
        G.active_endpoint({})
    assert G.active_endpoint({"GENOMELENS_MODEL_ENDPOINT": "127.0.0.1:8080/v1/"}) == "http://127.0.0.1:8080"


def test_preflight_and_the_per_call_gate_use_the_server_check_when_it_is_chosen(weights, monkeypatch):
    monkeypatch.setenv("GENOMELENS_MODEL_BACKEND", "openai-compatible")
    monkeypatch.setenv("GENOMELENS_MODEL_ENDPOINT", SERVER)
    monkeypatch.setattr(G, "_fetch_json", _server({"/props": {"model_path": str(weights)}}))
    monkeypatch.setattr(G, "_listener_args", _no_rpc)
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: pytest.fail("the Ollama daemon was asked"))
    assert G.preflight("m")["evidence"] == "llama.cpp /props model_path"
    assert G.enforce_local("m", "http://localhost:11434/api/chat")["endpoint"] == SERVER
    monkeypatch.setattr(G, "_fetch_json", _server({}))
    with pytest.raises(G.LocalModelUnavailable):
        G.preflight("m")
