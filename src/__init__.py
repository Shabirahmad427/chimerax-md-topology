from chimerax.core.toolshed import BundleAPI


class _BundleAPI(BundleAPI):
    @staticmethod
    def run_provider(session, name, manager, **kw):
        from chimerax.core.commands import BoolArg, OpenFileNameArg, PositiveIntArg
        from chimerax.open_command import OpenerInfo

        from .reader import open_topology

        class TopologyOpener(OpenerInfo):
            @property
            def open_args(self):
                return {
                    "coords": OpenFileNameArg,
                    "has_box": BoolArg,
                    "start": PositiveIntArg,
                    "step": PositiveIntArg,
                    "end": PositiveIntArg,
                    "slider": BoolArg,
                }

            def open(self, session, data, file_name, **kw):
                return open_topology(session, data, file_name, psf=name == "mdpsf", **kw)

        return TopologyOpener()


bundle_api = _BundleAPI()
