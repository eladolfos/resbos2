# ResBos2 MCP Server

An MCP server that lets Claude (or any MCP client) run ResBos2 calculations in plain language — no knowledge of config syntax or resummation physics required.

## Installation

```bash
cd mcp/
pip install -e ".[dev]"
```

## Registering with Claude Code

Add to your `.claude/settings.json` (project) or `~/.claude/settings.json` (global):

```json
{
  "mcpServers": {
    "resbos": {
      "command": "python",
      "args": ["-m", "resbos_mcp.server"],
      "env": {
        "RESBOS_BIN": "/path/to/installed/bin/resbos",
        "RESBOS_STATE_DIR": "/path/to/job/state/dir"
      }
    }
  }
}
```

## Environment variables

| Variable | Default | Description |
|---|---|---|
| `RESBOS_BIN` | `resbos` | Path to the resbos executable |
| `RESBOS_STATE_DIR` | `~/.resbos_mcp` | Where job state (jobs.json) is stored |

## Available tools

| Tool | Description |
|---|---|
| `list_processes` | All physics processes with descriptions |
| `list_calculation_modes` | XSec options explained |
| `list_presets` | Named starting-point configs |
| `explain_parameter` | Plain-language explanation of any config key |
| `create_config` | Generate a resbos.config from plain inputs |
| `validate_config` | Check a config file for errors before running |
| `run_calculation` | Launch resbos, returns a job ID |
| `get_job_status` | Check status + recent log of a job |
| `get_cross_section` | Extract the final cross-section result |
| `read_histogram` | Parse and display a .txt histogram file |
| `cancel_job` | Terminate a running job |

## Running tests

```bash
cd mcp/
python -m pytest
```
