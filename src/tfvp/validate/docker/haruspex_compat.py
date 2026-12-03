import runpy
import sys
import tensorflow as tf

# Enable TensorFlow 1-style execution.
tf.compat.v1.disable_v2_behavior()

# Restore legacy top-level names used by the original Haruspex code.
legacy_names = (
    "app",
    "train",
    "estimator",
    "ConfigProto",
    "Session",
    "random_uniform",
    "case",
    "to_int32",
    "to_float",
    "global_variables_initializer",
    "local_variables_initializer",
)

for name in legacy_names:
    if not hasattr(tf, name) and hasattr(tf.compat.v1, name):
        setattr(tf, name, getattr(tf.compat.v1, name))

# Restore legacy layers if available in this TensorFlow build.
if not hasattr(tf, "layers") and hasattr(tf.compat.v1, "layers"):
    tf.layers = tf.compat.v1.layers

# Preserve the original CLI arguments and the original script.
sys.argv = [
    "/opt/hpx/hpx_unet_190116.py",
    *sys.argv[1:],
]


# Restore numpy_input_fn if the TF 1.x compatibility API provides it.
legacy_estimator = tf.compat.v1.estimator

if not hasattr(tf.estimator, "inputs") and hasattr(legacy_estimator, "inputs"):
    tf.estimator.inputs = legacy_estimator.inputs


# Haruspex rescales a map to its working voxel size, predicts, and scales the
# prediction back with the inverse factor. Both steps round the shape, so the
# result can be a voxel larger than the map (12sn: 385 vs 384 per axis) and
# multiplying it with the map fails. Remember each rescaled shape and, when
# scaling back, use the per-axis factors that give the original shape exactly.
from scipy import ndimage  # noqa: E402

_zoom = ndimage.zoom
_rescaled_from = {}


def _zoom_back_exactly(data, zoom, *args, **kwargs):
    source = _rescaled_from.get(tuple(data.shape))
    import numpy

    factors = numpy.atleast_1d(numpy.asarray(zoom, dtype=float)).tolist()  # Haruspex passes numpy arrays
    if len(factors) == 1:
        factors = factors * data.ndim
    if source is not None:
        exact = [target / current for target, current in zip(source, data.shape)]
        if all(abs(f - e) / e < 0.05 for f, e in zip(factors, exact)):  # the inverse of the earlier rescaling
            return _zoom(data, exact, *args, **kwargs)
    result = _zoom(data, zoom, *args, **kwargs)
    if result.shape != data.shape:
        _rescaled_from[tuple(result.shape)] = tuple(data.shape)
    return result


ndimage.zoom = _zoom_back_exactly


runpy.run_path(
    "/opt/hpx/hpx_unet_190116.py",
    run_name="__main__",
)
