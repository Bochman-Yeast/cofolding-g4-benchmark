
import sys, torch, typing, collections, builtins
import omegaconf
from omegaconf import DictConfig, ListConfig
from omegaconf.base import ContainerMetadata, Metadata
from omegaconf.nodes import AnyNode, StringNode, IntegerNode, FloatNode, BooleanNode
safe=[DictConfig, ListConfig, ContainerMetadata, Metadata, AnyNode, StringNode, IntegerNode, FloatNode, BooleanNode, typing.Any, collections.defaultdict, dict, list, int, float, str, bool]
try:
    import boltz.model.models.boltz2 as b2
except Exception: pass
torch.serialization.add_safe_globals(safe)
from boltz.main import cli
sys.argv[0]='boltz'
cli()
