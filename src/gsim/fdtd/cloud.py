"""FDTD dry-run selection and validation on the shared cloud lifecycle."""

from __future__ import annotations

from collections.abc import Generator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from gsim.common.cloud import CloudJobMixin, Verbosity


class CloudWorkflowMixin(CloudJobMixin):
    """Keep preview and full jobs distinct while sharing upload/cache handling.

    A dry run writes ``run.dry_run = true`` into ``config.json``, so its input
    hash differs from the hash of the full run. A cache lookup for a dry run
    can only match another dry run, and a full run never matches a dry run.
    """

    _dry_run: bool = False

    @contextmanager
    def _submit_as(self, dry_run: bool) -> Generator[None]:
        """Submit in one mode and keep that mode only if a new job was recorded.

        When the inputs cannot be written or uploaded, ``_job_id`` still names
        the previous job, whose results must be read in its own mode.
        """
        mode, job_id = self._dry_run, self._job_id
        self._dry_run = dry_run
        try:
            yield
        except BaseException:
            if self._job_id == job_id:
                self._dry_run = mode
            raise

    def upload(self, *, verbose: bool = True, dry_run: bool = False) -> str:
        """Upload inputs for a full simulation or source-mode preview.

        Args:
            verbose: Print progress messages.
            dry_run: Write inputs for a preview that does no time stepping.

        Returns:
            The ``job_id`` of the uploaded job.
        """
        with self._submit_as(dry_run):
            return super().upload(verbose=verbose)

    def run(
        self,
        parent_dir: str | Path | None = None,
        *,
        verbose: Verbosity = "status",
        wait: bool = True,
        check_cache: bool = False,
        poll_interval: float = 5.0,
        dry_run: bool = False,
    ) -> Any:
        """Run cloud FDTD, or inspect grid and source modes without time stepping.

        Args:
            parent_dir: Where to create the sim directory.
            verbose: ``"quiet"``, ``"status"`` or ``"full"``.
            wait: Block until results are ready. If ``False``, return the job id.
            check_cache: Reuse a finished job with byte-identical inputs. A dry
                run only matches another dry run.
            poll_interval: Seconds between status polls while waiting.
            dry_run: Ask the solver for the grid and the source mode only.

        Returns:
            The parsed result when ``wait`` is true, else the ``job_id``.

        Raises:
            RuntimeError: If ``dry_run`` is true and the cloud solver returns a
                result that did time stepping.
        """
        with self._submit_as(dry_run):
            return super().run(
                parent_dir,
                verbose=verbose,
                wait=wait,
                check_cache=check_cache,
                poll_interval=poll_interval,
            )

    def wait_for_results(
        self,
        *,
        verbose: Verbosity = "status",
        parent_dir: str | Path | None = None,
        poll_interval: float = 5.0,
    ) -> Any:
        """Retrieve results and reject backends that ignored a dry-run request.

        Args:
            verbose: ``"quiet"``, ``"status"`` or ``"full"``.
            parent_dir: Where to create the sim-data directory.
            poll_interval: Seconds between status polls.

        Returns:
            The parsed result.

        Raises:
            RuntimeError: If this is a dry run and the result did time stepping
                or has no source mode for an eigenmode source.
        """
        result = super().wait_for_results(
            verbose=verbose,
            parent_dir=parent_dir,
            poll_interval=poll_interval,
        )
        if self._dry_run and (
            not getattr(result, "dry_run", False)
            or result.convergence.get("timesteps_run") != 0
            or (result.excitation_type == "eigenmode" and result.source_mode is None)
        ):
            raise RuntimeError(
                "The cloud FDTD solver does not support dry runs yet: the job "
                "did time stepping or returned no source mode. Run without "
                "dry_run=True."
            )
        return result


__all__ = ["CloudWorkflowMixin"]
