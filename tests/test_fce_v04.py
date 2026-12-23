import pytest
from experiments.fundamental_constants.fce_v04 import discover_order

@pytest.mark.parametrize('order', [2,4,6])
@pytest.mark.parametrize('center,asym', [(0.5,0.0),(0.37,0.18)])
def test_black_box_discovers_shifted_asymmetric_critical_order(order,center,asym):
    def function(x):
        y=x-center
        return 1.7-y**order+asym*y**(order+1)+0.12*y**(order+2)
    result=discover_order(function)
    assert result.critical_point == pytest.approx(center,abs=3e-4)
    assert result.classified_order == order
    assert result.fit_r_squared > 0.995

def test_ambiguous_equal_maxima_are_rejected():
    function=lambda x: 1.0-min((x-.3)**2,(x-.7)**2)
    with pytest.raises(ValueError,match='ambíguo'):
        discover_order(function)

def test_flat_function_without_interior_peak_is_rejected():
    with pytest.raises(ValueError,match='nenhum máximo'):
        discover_order(lambda x:x)

def test_small_observation_noise_preserves_quadratic_class():
    result=discover_order(lambda x: 1.5-(x-.43)**2,relative_noise=1e-9)
    assert result.classified_order==2
