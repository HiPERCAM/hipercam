"""SVG export for Qt versions that support SVG 1.1 clipping."""

from xml.dom import minidom

import pyqtgraph.exporters as exporters
from pyqtgraph.GraphicsScene.exportDialog import ExportDialog
from pyqtgraph.Qt import QtCore, QtGui, QtSvg, QtWidgets


def render_svg(exporter, width, height, background, scaling_stroke=False):
    """Render an exporter's scene or selected item to SVG bytes."""
    width, height = float(width), float(height)
    if width <= 0 or height <= 0:
        raise ValueError(f"Cannot export SVG with size {width:g} x {height:g}")
    generator = QtSvg.QSvgGenerator(QtSvg.QSvgGenerator.SvgVersion.Svg11)
    data = QtCore.QByteArray()
    buffer = QtCore.QBuffer(data)
    if not buffer.open(QtCore.QIODevice.OpenModeFlag.WriteOnly):
        raise OSError("Unable to open SVG output buffer")
    generator.setOutputDevice(buffer)
    generator.setSize(QtCore.QSize(max(1, round(width)), max(1, round(height))))
    target = QtCore.QRectF(0, 0, width, height)
    generator.setViewBox(target)
    painter = QtGui.QPainter()
    if not painter.begin(generator):
        buffer.close()
        raise OSError("Unable to start SVG rendering")
    try:
        painter.fillRect(target, background)
        exporter.setExportMode(True, {
            "antialias": True,
            "background": background,
            "painter": painter,
            "resolutionScale": width / exporter.getTargetRect().width(),
        })
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
        exporter.getScene().render(painter, target, exporter.getSourceRect())
    finally:
        exporter.setExportMode(False)
        painter.end()
        buffer.close()
    result = bytes(data)
    if scaling_stroke:
        document = minidom.parseString(result)
        for element in document.getElementsByTagName("*"):
            if element.getAttribute("vector-effect") == "non-scaling-stroke":
                element.removeAttribute("vector-effect")
        result = document.toxml(encoding="UTF-8")
    return result


class SVGExporter(exporters.SVGExporter):
    """Use Qt's SVG 1.1 renderer in the pyqtgraph export dialog."""

    def export(self, fileName=None, toBytes=False, copy=False):
        if fileName is None and not toBytes and not copy:
            self.fileSaveDialog(filter="Scalable Vector Graphics (*.svg)")
            return
        data = render_svg(
            self, self.params["width"], self.params["height"],
            self.params["background"], self.params["scaling stroke"],
        )
        if toBytes:
            return data
        if copy:
            mime = QtCore.QMimeData()
            mime.setData("image/svg+xml", QtCore.QByteArray(data))
            QtWidgets.QApplication.clipboard().setMimeData(mime)
        else:
            with open(fileName, "wb") as output:
                output.write(data)

    def fileSaveFinished(self, fileName):
        try:
            super().fileSaveFinished(fileName)
        except Exception as error:
            QtWidgets.QMessageBox.critical(
                self.getScene().views()[0], "SVG export failed", str(error)
            )


class SVGExportDialog(ExportDialog):
    """Select the clipping-capable exporter only for this plot window."""

    def exportFormatChanged(self, item, previous):
        if item is not None and item.expClass is exporters.SVGExporter:
            item.expClass = SVGExporter
        super().exportFormatChanged(item, previous)

    def copyClicked(self):
        if not isinstance(self.currentExporter, SVGExporter):
            super().copyClicked()
            return
        try:
            super().copyClicked()
        except Exception as error:
            QtWidgets.QMessageBox.critical(self, "SVG export failed", str(error))
