"""Command-line interface: `pertctx <command>`.

Subcommands (download, preprocess, train, evaluate, ...) are added as each
phase is built.
"""

import argparse
import sys

import requests
import yaml

from pertctx import __version__
from pertctx.config import load_config
from pertctx.data.download import ChecksumError, download, load_sources, verify


def _cmd_config(args: argparse.Namespace) -> int:
    """Print the fully resolved configuration (after local overrides)."""
    cfg = load_config(args.config)
    print(yaml.safe_dump(cfg.to_dict(), sort_keys=False), end="")
    return 0


def _selected_sources(names: list[str]) -> list:
    sources = load_sources()
    unknown = [n for n in names if n not in sources]
    if unknown:
        raise SystemExit(f"unknown data source(s): {unknown}. See `pertctx data list`.")
    return [sources[n] for n in names] if names else list(sources.values())


def _cmd_data_list(args: argparse.Namespace) -> int:
    """Show every source, its size, and whether it is present locally."""
    data_dir = load_config(args.config).paths.data_dir
    for src in load_sources().values():
        status = "present" if src.path(data_dir).exists() else "missing"
        print(f"{src.name:45s} {src.size_bytes / 1e9:7.2f} GB  {status}")
    return 0


def _cmd_data_download(args: argparse.Namespace) -> int:
    data_dir = load_config(args.config).paths.data_dir
    for src in _selected_sources(args.names):
        path = download(src, data_dir, force=args.force)
        print(f"OK  {src.name} -> {path}")
    return 0


def _cmd_data_verify(args: argparse.Namespace) -> int:
    """Re-check size and MD5 of downloaded files. Exit code 1 if any fail."""
    data_dir = load_config(args.config).paths.data_dir
    failed = 0
    for src in _selected_sources(args.names):
        try:
            verify(src, data_dir)
            print(f"OK       {src.name}")
        except FileNotFoundError:
            print(f"MISSING  {src.name}")
            failed += bool(args.names)  # only an error if the file was asked for by name
        except ChecksumError as err:
            print(f"BAD      {err}")
            failed += 1
    return 1 if failed else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pertctx",
        description="Context-aware prediction of responses to CRISPR perturbations.",
    )
    parser.add_argument("--version", action="version", version=f"pertctx {__version__}")
    parser.add_argument(
        "--config",
        default=None,
        help="path to a config YAML (default: configs/default.yaml)",
    )

    sub = parser.add_subparsers(dest="command", metavar="<command>")
    p_config = sub.add_parser("config", help="show the resolved configuration")
    p_config.set_defaults(func=_cmd_config)

    p_data = sub.add_parser("data", help="list, download and verify external data")
    data_sub = p_data.add_subparsers(dest="data_command", metavar="<action>", required=True)

    p_list = data_sub.add_parser("list", help="show data sources and local status")
    p_list.set_defaults(func=_cmd_data_list)

    p_dl = data_sub.add_parser("download", help="download and verify sources")
    p_dl.add_argument("names", nargs="+", help="source name(s) from `pertctx data list`")
    p_dl.add_argument("--force", action="store_true", help="re-download even if present")
    p_dl.set_defaults(func=_cmd_data_download)

    p_verify = data_sub.add_parser("verify", help="re-check size and MD5 of downloaded files")
    p_verify.add_argument("names", nargs="*", help="source name(s); default: all present")
    p_verify.set_defaults(func=_cmd_data_verify)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    try:
        return args.func(args)
    except (ChecksumError, requests.RequestException, OSError, ValueError) as err:
        # Expected failures (bad config, network, checksum): one clear line, no traceback.
        print(f"error: {err}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
