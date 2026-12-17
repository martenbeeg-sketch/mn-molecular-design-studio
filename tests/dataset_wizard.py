"""Drive the same Datasets dialog as a library or tool user."""


def source(app, value, *, opening=True):
    if opening:
        app.button(key="datasets-import").click().run()
    assert not app.exception
    assert not any(box.key == "molecular-import-group" for box in app.selectbox)
    app.segmented_control(key="molecular-import-source").set_value(value).run()
    assert not app.exception


def paste(app, text, method="SMILES", *, opening=True):
    if opening:
        source(app, "Paste data")
    app.text_area(key="molecular-import-paste").set_value(text).run()
    detected = next(item for item in app.selectbox if item.label == "Read as")
    if detected.value != method:
        detected.select(method).run()
    app.button(key="molecular-import-inspect").click().run()
    assert not app.exception
    for field in app.selectbox:
        if field.label == "Sequence type" and field.value is None:
            field.select("protein").run()
    app.button(key="molecular-import-review").click().run()
    assert not app.exception


def identify(app, identifier, *, opening=True):
    source(app, "From identifier", opening=opening)
    app.text_input(key="molecular-import-identifier").set_value(identifier).run()
    app.button(key="molecular-import-inspect").click().run()
    assert not app.exception


def destination(app, name="", *, group="", inspect=False):
    if inspect:
        app.button(key="molecular-import-review").click().run()
    assert not app.button(key="molecular-import-next").disabled
    app.button(key="molecular-import-next").click().run()
    assert not app.exception
    if group:
        app.selectbox(key="molecular-import-group").select(group).run()
    if name:
        app.text_input(key="molecular-import-group-name").set_value(name).run()


def edit_source(app):
    app.button(key="molecular-import-back").click().run()
    app.button(key="molecular-import-back").click().run()
    assert not app.exception
