"""Command-line self-diagnostic: ``q2-consensus-taxonomy-check``."""
import importlib
import sys


def check_environment() -> bool:
    ok = True
    print("q2-consensus-taxonomy environment check")
    print(f"  Python {sys.version.split()[0]}")

    for module in ("pandas", "qiime2", "q2_types"):
        try:
            mod = importlib.import_module(module)
            print(f"  [ok]   {module} {getattr(mod, '__version__', '')}")
        except Exception as exc:  # pragma: no cover - depends on env
            ok = False
            print(f"  [FAIL] {module}: {exc}")

    try:
        from q2_consensus_taxonomy._taxonomy import load_synonyms
        print(f"  [ok]   built-in synonyms: {len(load_synonyms())} entries")
    except Exception as exc:
        ok = False
        print(f"  [FAIL] built-in synonyms: {exc}")

    try:
        from q2_consensus_taxonomy.plugin_setup import plugin
        actions = ", ".join(sorted(plugin.actions))
        print(f"  [ok]   plugin '{plugin.name}' {plugin.version}: {actions}")
    except Exception as exc:
        ok = False
        print(f"  [FAIL] plugin registration: {exc}")

    print("Environment ready." if ok else "Environment check FAILED.")
    return ok


def main():
    sys.exit(0 if check_environment() else 1)


if __name__ == "__main__":
    main()
