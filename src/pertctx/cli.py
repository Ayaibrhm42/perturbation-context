"""Command-line interface: `pertctx <command>`.

Subcommands (download, preprocess, train, evaluate, ...) are added as each
phase is built.
"""

import argparse

import yaml

from pertctx import __version__
from pertctx.config import load_config


def _cmd_config(args: argparse.Namespace) -> int:
    """Print the fully resolved configuration (after local overrides)."""
    cfg = load_config(args.config)
    print(yaml.safe_dump(cfg.to_dict(), sort_keys=False), end="")
    return 0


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
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
