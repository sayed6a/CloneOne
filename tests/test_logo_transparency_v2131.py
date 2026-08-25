from importlib.resources import files

from PIL import Image


def test_packaged_logo_has_transparent_background():
    logo=files("cloneone").joinpath("assets/cloneone_logo.png")
    with Image.open(logo) as image:
        rgba=image.convert("RGBA")
        assert rgba.getpixel((0,0))[3] == 0
        assert rgba.getpixel((image.width-1, image.height-1))[3] == 0
