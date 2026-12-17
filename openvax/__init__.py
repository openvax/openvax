# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""OpenVax: lightweight, friendly CLI front door to neoantigen / TSA prediction."""

from .guide import (
    EnvironmentCheck,
    ToolStatus,
    check_environment,
    render_check_report,
    render_route_plan,
    render_welcome_guide,
)
from .router import (
    OPENVAX_PATHS,
    PATH_DIRECT,
    PATH_HYBRID,
    PATH_MULTIMODAL,
    PATH_RAW_NGS,
    PATHS_BY_ID,
    VALID_BACKENDS,
    OpenVaxRequest,
    PathDescription,
    RouteDecision,
    StepPreview,
    build_vaxrank_argv,
    execute_route,
    route_request,
)
from .style import (
    Styler,
    should_use_color,
    strip_ansi,
    visible_len,
)
from .version import __version__

__all__ = [
    "OPENVAX_PATHS",
    "PATHS_BY_ID",
    "PATH_DIRECT",
    "PATH_HYBRID",
    "PATH_MULTIMODAL",
    "PATH_RAW_NGS",
    "VALID_BACKENDS",
    "EnvironmentCheck",
    "OpenVaxRequest",
    "PathDescription",
    "RouteDecision",
    "StepPreview",
    "Styler",
    "ToolStatus",
    "__version__",
    "build_vaxrank_argv",
    "check_environment",
    "execute_route",
    "render_check_report",
    "render_route_plan",
    "render_welcome_guide",
    "route_request",
    "should_use_color",
    "strip_ansi",
    "visible_len",
]
