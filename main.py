import sys
import os
from PyQt6.QtWidgets import QApplication, QLabel, QStyle, QLineEdit, \
    QDialog, QInputDialog, QFrame, QDialogButtonBox, QMessageBox, \
    QMainWindow, QToolBar, QHBoxLayout, QComboBox, QRadioButton, \
    QButtonGroup, QScrollArea, QTableWidget, QTableWidgetItem, \
    QVBoxLayout, QWidget, QPushButton, QFormLayout
from PyQt6.QtGui import QFont, QPixmap
from PyQt6.QtCore import Qt
from PyQt6.QtSql import QSqlDatabase, QSqlQueryModel, QSqlQuery
from PyQt6.QtGui import QAction
import aerosandbox as asb
import aerosandbox.numpy as np
import pyvista as pv
import pyqtgraph as pg
from pyvistaqt import QtInteractor
import copy
from dataclasses import dataclass
import casadi
#фикс для прикрепления файлов касади к exe
_casadi_dll_directory = os.add_dll_directory(
        os.path.dirname(casadi.__file__))


def clear_form_layout(layout):
    while layout.rowCount() > 0:
        row_data = layout.takeRow(0)
        for item in (row_data.labelItem, row_data.fieldItem):
            if item is not None and item.widget() is not None:
                item.widget().deleteLater()


@dataclass
class Battery:
    name: str
    cell_num: int
    cell_weight_g: float
    cell_voltage: float
    coordinates: list


objects = {
    'name': 'NewPlane',
    'propdb': 'propellers',
    'engidb': 'electric_motors'}
tree_style = """
    QPushButton {
        background-color: rgba(128, 128, 128, 64);
        color: black;
        border: none;
        text-align: left;
    }
    QPushButton:hover {
        background-color: rgba(255, 255, 255, 128);
    }
"""
main_style = """
    QMainWindow {
        background-color: #A1D4E1
    }
    QScrollArea {
        background-color: #BCBBB8
    }
    QWidget {
        background-color: #ADADA5
        border: 4px solid #231F20
        border-radius: 5px
        opacity: 0.0
    }
    QPushButton {
        background-color: #ADADA5
        border: 4px solid #231F20
        border-radius: 15px
    }
    QFrame {
        background-color: #1e1e1e;
        border: 2px solid #00ffcc;
        border-radius: 15px;
    }
"""
default = {
    'kv': 1850,
    'R0': 0.25,
    'I0': 0.61,
    'motor_id': 10,
    'a': 0.11,
    'b': 0.17,
    'c': 0.006,
    'd': 0.004,
    'e': -0.018,
    'diameter': 0.254,
    'prop_id': 18,
    'mass_g': 80
}

#для масштабирования графика
class PlainAxisItem(pg.AxisItem):
    def tickStrings(self, values, scale, spacing):
        return [f"{value:.8f}".rstrip('0').rstrip('.') for value in values]

#окно редактора
class EditWindow(QWidget):
    def __init__(self):
        super().__init__()
        self.EditedObject = None
        self.resize(900, 300)

        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)

        self.H_lay = QHBoxLayout()
        self.setLayout(self.H_lay)

    def setup_renderer(self):
        self.LocRen = QtInteractor(self)
        self.H_lay.addWidget(self.LocRen)
        self.LocRen.reset_camera()
        self.LocRen.add_axes()
        self.LocRen.enable_ssao(radius=0.5, bias=0.01)
        self.LocRen.enable_terrain_style()
        self.LocRen.setMaximumWidth(200)

    def display_params(self):
        if isinstance(self.EditedObject, asb.Wing):
            a = 'Wing'
        elif isinstance(self.EditedObject, asb.Fuselage):
            a = 'Fuselage'
        elif isinstance(self.EditedObject, asb.Propulsor):
            a = 'Propulsor'
        elif isinstance(self.EditedObject, str):
            a = 'Database'
        else:
            a = 'Battery'
        #настройка графика для движителей
        if a == 'Propulsor':
            self.graph = pg.PlotWidget(axisItems={
                'left': PlainAxisItem(orientation='left'),
                'bottom': PlainAxisItem(orientation='bottom')
            })
            self.graph.setBackground('black')
            self.H_lay.addWidget(self.graph)
            self.copy_options = {}
            self.copy_options['prop_id'] = \
                self.EditedObject.analysis_specific_options['prop_id']
            self.copy_options['motor_id'] = \
                self.EditedObject.analysis_specific_options['motor_id']

        self.edit_scroll = QScrollArea()
        self.H_lay.addWidget(self.edit_scroll)
        self.edit_container = QWidget()
        self.edit_scroll.setWidgetResizable(True)
        self.edit_scroll.setWidget(self.edit_container)
        self.edit_scroll.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.edit_lay = QVBoxLayout(self.edit_container)
        #настройка для секционных элементов
        if a == 'Wing' or a == 'Fuselage':
            if a == 'Wing':
                self.XsecsTable = QTableWidget(len(self.EditedObject.xsecs), 6)
                self.XsecsTable.setHorizontalHeaderLabels(
                    ["X", "Y", "Z", "Хорда", "Профиль", "Поворот"])
                for i in range(len(self.EditedObject.xsecs)):
                    xsec = self.EditedObject.xsecs[i]
                    self.XsecsTable.setItem(
                        i, 0, QTableWidgetItem(str(xsec.xyz_le[0])))
                    self.XsecsTable.setItem(
                        i, 1, QTableWidgetItem(str(xsec.xyz_le[1])))
                    self.XsecsTable.setItem(
                        i, 2, QTableWidgetItem(str(xsec.xyz_le[2])))
                    self.XsecsTable.setItem(
                        i, 3, QTableWidgetItem(str(xsec.chord)))
                    self.XsecsTable.setItem(
                        i, 4, QTableWidgetItem(str(xsec.airfoil.name)))
                    self.XsecsTable.setItem(
                        i, 5, QTableWidgetItem(str(xsec.twist)))
            else:
                self.XsecsTable = QTableWidget(len(self.EditedObject.xsecs), 6)
                self.XsecsTable.setHorizontalHeaderLabels(
                    ["X", "Y", "Z", "Высота", "Ширина", "Форма"])
                for i in range(len(self.EditedObject.xsecs)):
                    xsec = self.EditedObject.xsecs[i]
                    self.XsecsTable.setItem(
                        i, 0, QTableWidgetItem(str(xsec.xyz_c[0])))
                    self.XsecsTable.setItem(
                        i, 1, QTableWidgetItem(str(xsec.xyz_c[1])))
                    self.XsecsTable.setItem(
                        i, 2, QTableWidgetItem(str(xsec.xyz_c[2])))
                    self.XsecsTable.setItem(
                        i, 3, QTableWidgetItem(str(xsec.height)))
                    self.XsecsTable.setItem(
                        i, 4, QTableWidgetItem(str(xsec.width)))
                    self.XsecsTable.setItem(
                        i, 5, QTableWidgetItem(str(xsec.shape)))
            self.XsecsTable.cellChanged.connect(self.update_xsec)
            self.edit_lay.addWidget(self.XsecsTable)
            self.addXsecBut = QPushButton("Добавить сечение")
            self.addXsecBut.clicked.connect(self.add_xsec)
            self.edit_lay.addWidget(self.addXsecBut)
        #настройка для движетелей
        elif a == 'Propulsor':
            self.cent_only = QFormLayout()
            self.edit_lay.addLayout(self.cent_only)
            self.center_edit = QLineEdit(str(self.EditedObject.xyz_c))
            self.center_lab = QLabel('центр:')
            self.cent_only.addRow(self.center_lab, self.center_edit)
            self.center_edit.returnPressed.connect(
                lambda checked=False: self.Prop_cent_upd(
                    self.center_edit.text()))
            self.prop_edit = QRadioButton("пропеллер")
            self.motor_edit = QRadioButton("двигатель")
            self.edit_lay.addWidget(self.prop_edit)
            self.edit_lay.addWidget(self.motor_edit)

            self.prop_edit.setChecked(True)
            self.type_selection = QButtonGroup(self)
            self.type_selection.addButton(self.prop_edit, 1)
            self.type_selection.addButton(self.motor_edit, 2)
            self.type_selection.idClicked.connect(self.type_edit_changed)
            # после перерыва перенести в функцию изменения
            self.Propdrop = QComboBox()
            if QSqlDatabase.contains():
                self.db = QSqlDatabase.database()
            else:
                self.db = QSqlDatabase.addDatabase("QSQLITE")
                self.db.setDatabaseName(
                    "propulsion_database_standalone.sqlite")
            if not self.db.isOpen():
                self.db.open()
            if self.db.isOpen():
                self.prop_model = QSqlQueryModel()
                self.prop_model.setQuery("SELECT * FROM propellers")
                self.motor_model = QSqlQueryModel()
                self.motor_model.setQuery("SELECT * FROM electric_motors")
                self.model = self.prop_model
            else:
                print("Failed to open database")

            self.edit_type = 1

            self.Propdrop.setModel(self.model)

            self.Propdrop.setModelColumn(1)
            self.Propdrop.setCurrentIndex(
                default['prop_id'])  # дефолтный проп 8 на 6

            self.Propdrop.currentIndexChanged.connect(self.update_propulsor)
            self.edit_lay.addWidget(self.Propdrop)
            self.paramzha = QFormLayout()
            self.edit_lay.addLayout(self.paramzha)
        #настройка для батарей
        elif a == 'Battery':
            self.paramzha = QFormLayout()
            self.hLay = QHBoxLayout()
            self.edit_lay.addLayout(self.hLay)
            self.imageLabel = QLabel(self)
            self.imageLabel.setAlignment(Qt.AlignmentFlag.AlignCenter)
            pixmap = QPixmap("18650.png")
            self.imageLabel.setPixmap(pixmap.scaledToHeight(
                200, Qt.TransformationMode.SmoothTransformation))
            self.hLay.addWidget(self.imageLabel)
            self.hLay.addLayout(self.paramzha)
            option_labels = {}
            for i in self.EditedObject.__dict__:
                if i == 'name':
                    option_labels[i] = QLabel(
                        str(self.EditedObject.__dict__[i]))
                else:
                    option_labels[i] = QLineEdit(
                        str(self.EditedObject.__dict__[i]))
                self.paramzha.addRow(QLabel(i), option_labels[i])
            for i in option_labels:
                if not i == 'name':
                    option_labels[i].returnPressed.connect(
                        lambda checked=False,
                        id=i,
                        label=option_labels[i]: self.battery_edit(
                            id,
                            label.text()))
        #остальная часть настройки для движетелей
        else:
            self.Propdrop = QComboBox()
            if QSqlDatabase.contains():
                self.db = QSqlDatabase.database()
            else:
                self.db = QSqlDatabase.addDatabase("QSQLITE")
                self.db.setDatabaseName(
                    "propulsion_database_standalone.sqlite")
            if not self.db.isOpen():
                self.db.open()
            if self.db.isOpen():
                self.prop_model = QSqlQueryModel()
                self.prop_model.setQuery(f"SELECT * FROM {self.EditedObject}")
            else:
                print("Failed to open database")
            self.Propdrop.setModel(self.prop_model)
            self.Propdrop.setModelColumn(1)
            self.Propdrop.currentIndexChanged.connect(self.dataRen)
            self.edit_lay.addWidget(self.Propdrop)

            self.query = QSqlQuery()
            if self.EditedObject == 'propellers':
                self.params = ['name', 'diameter_in', 'pitch_in', 'ct_a',
                               'ct_b', 'cq_c', 'cq_d', 'cq_e']
                self.table = 'propellers'
            else:
                self.params = [
                    'model',
                    'outer_diameter_mm',
                    'overall_length_mm',
                    'aerosandbox_kv',
                    'aerosandbox_resistance_ohm',
                    'aerosandbox_no_load_current_a']
                self.table = 'electric_motors'
            self.paramzha = QFormLayout()
            self.edit_lay.addLayout(self.paramzha)
            self.query.prepare(
                f'SELECT {
                    ', '.join(
                        self.params)} FROM {
                    self.table} WHERE id = :id')
    #показ данных датабазы
    def dataRen(self, index):
        self.current_index = index + 1
        clear_form_layout(self.paramzha)
        self.option_labels = {}
        self.query.bindValue(':id', self.current_index)
        if self.query.exec():
            if self.query.next():
                for col_idx, param_name in enumerate(self.params):
                    val = self.query.value(col_idx)
                    text_val = "" if val is None else str(val)
                    self.option_labels[param_name] = QLineEdit(text_val)
                    self.paramzha.addRow(
                        QLabel(param_name), self.option_labels[param_name])

        self.deleteBut = QPushButton('Удалить')
        self.editBut = QPushButton('Редактировать')
        self.newBut = QPushButton('Новый')
        self.editBut.clicked.connect(self.commitData)
        self.deleteBut.clicked.connect(self.deleteData)
        self.newBut.clicked.connect(self.NewData)
        self.paramzha.addRow(self.deleteBut, self.editBut)
        self.paramzha.addRow(self.newBut)
    #удаление
    def deleteData(self):
        reply = QMessageBox.question(
            self,
            "Подтверждение удаления",
            f"Вы уверены, что хотите удалить запись с ID {
                self.current_index}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
        if reply != QMessageBox.StandardButton.Yes:
            return

        delete_query = QSqlQuery()
        if not delete_query.prepare(
            f"DELETE FROM {
                self.table} WHERE id = :id"):
            print("Ошибка подготовки SQL:", delete_query.lastError().text())
            return

        delete_query.bindValue(":id", self.current_index)

        if delete_query.exec():
            if delete_query.numRowsAffected() > 0:
                self.prop_model.setQuery(f"SELECT * FROM {self.EditedObject}")
        else:
            print("Ошибка SQLite:", delete_query.lastError().text())
    #изменение
    def commitData(self):
        param_query = ''
        for i in self.option_labels:
            if param_query != '':
                param_query += ', '
            param_query += i + " = '" + self.option_labels[i].text() + "'"
        edit = QSqlQuery()
        edit.prepare(f'''UPDATE {self.table}
        SET {param_query}
        WHERE id = :id''')
        edit.bindValue(':id', self.current_index)

        if edit.exec():
            pass
    #создание
    def NewData(self):
        columns = list(self.option_labels)
        placeholders = ', '.join('?' for _ in columns)
        query = QSqlQuery()
        query.prepare(
            f"INSERT INTO {self.table} ({', '.join(columns)}) "
            f"VALUES ({placeholders})")
        for column in columns:
            query.addBindValue(self.option_labels[column].text())

        if query.exec():
            self.prop_model.setQuery(f"SELECT * FROM {self.table}")
        else:
            print("Ошибка SQLite:", query.lastError().text())
    #редактирование координат ВМГ
    def Prop_cent_upd(self, text):
        self.EditedObject.xyz_c = np.array(
            [float(item.strip()) for item in text.strip("[]").split()])
    #вызов редактирования данных батареи
    def battery_edit(self, parameter, text):
        batt = self.EditedObject
        match parameter:
            case 'cell_num':
                batt.cell_num = int(text)
            case 'cell_weight_g':
                batt.cell_weight_g = float(text)
            case 'cell_voltage':
                batt.cell_voltage = float(text)
            case 'coordinates':
                batt.coordinates = [float(item.strip())
                                    for item in text.strip("[]").split(",")]
    #изменялка меню движителя
    def type_edit_changed(self, button_id):
        if button_id == 1:
            self.Propdrop.blockSignals(True)
            self.edit_type = 1
            self.model = self.prop_model
            self.Propdrop.setModel(self.model)
            self.Propdrop.setModelColumn(1)
            self.Propdrop.setCurrentIndex(
                self.EditedObject.analysis_specific_options['prop_id'] - 1)
            self.Propdrop.blockSignals(False)
        else:
            self.Propdrop.blockSignals(True)
            self.edit_type = 2
            self.model = self.motor_model
            self.Propdrop.setModel(self.model)
            self.Propdrop.setModelColumn(1)
            self.Propdrop.setCurrentIndex(
                self.EditedObject.analysis_specific_options['motor_id'] - 1)
            self.Propdrop.blockSignals(False)
    #обновлялка ВМГ
    def update_propulsor(self, index):
        options = self.EditedObject.analysis_specific_options
        if self.edit_type == 1:
            options['a'] = float(self.model.record(index).value("ct_a"))
            options['b'] = float(self.model.record(index).value("ct_b"))
            options['c'] = float(self.model.record(index).value("cq_c"))
            options['d'] = float(self.model.record(index).value("cq_d"))
            options['e'] = float(self.model.record(index).value("cq_e"))
            options['diameter'] = float(
                self.model.record(index).value("diameter_in")) * 0.0254
            self.EditedObject.radius = options['diameter'] / 2
            options['pitch_in'] = float(
                self.model.record(index).value("pitch_in"))
            options['eta_prop'] = float(
                self.model.record(index).value("eta_propulsive_max"))
            options['g_per_w'] = float(
                self.model.record(index).value("thrust_g_per_w_max"))
            options['FOM'] = float(self.model.record(
                index).value("figure_of_merit_max"))
            options['prop_id'] = int(self.model.record(index).value("id"))
            option_labels = []
            clear_form_layout(self.paramzha)
            for i in options:
                option_labels.append((QLabel(i), QLabel(str(options[i]))))
                self.paramzha.addRow(*option_labels[-1])
            left_axis = self.graph.getAxis('left')
            left_axis.enableAutoSIPrefix(False)
            bottom_axis = self.graph.getAxis('bottom')
            bottom_axis.enableAutoSIPrefix(False)

            self.graph.clear()

            y = [i / 10 ** 8 for i in range(int(options['a'] * 10 ** 8),
                                            0, -int(options['b'] * 10 ** 8
                                            / 3))] + [0]
            x = [(options['a'] - i) / options['b'] for i in y]
            self.graph.plot(x, y, pen=pg.mkPen('r', width=2))
            self.graph.setLabel('left', 'Ct')
            self.graph.setLabel('bottom', 'J')
        else:
            options['R0'] = float(self.model.record(
                index).value("aerosandbox_resistance_ohm"))
            options['kv'] = float(
                self.model.record(index).value("aerosandbox_kv"))
            options['I0'] = float(self.model.record(
                index).value("aerosandbox_no_load_current_a"))
            options['diameter_eng'] = float(
                self.model.record(index).value("outer_diameter_mm")) / 1000
            options['height_eng'] = float(
                self.model.record(index).value("overall_length_mm")) / 1000
            options['motor_id'] = int(self.model.record(index).value("id"))
            option_labels = []
            clear_form_layout(self.paramzha)
            for i in options:
                option_labels.append((QLabel(i), QLabel(str(options[i]))))
                self.paramzha.addRow(*option_labels[-1])
    #Добавить шпангоут(секцию)
    def add_xsec(self):
        new_xsec = copy.deepcopy(self.EditedObject.xsecs[-1])
        if isinstance(self.EditedObject, asb.Wing):
            new_xsec.xyz_le[1] += 0.1
        elif isinstance(self.EditedObject, asb.Fuselage):
            new_xsec.xyz_c[0] += 0.1
        self.EditedObject.xsecs.append(new_xsec)
        self.XsecsTable.setRowCount(len(self.EditedObject.xsecs))
        if isinstance(self.EditedObject, asb.Wing):
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 0,
                QTableWidgetItem(str(new_xsec.xyz_le[0])))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 1,
                QTableWidgetItem(str(round(new_xsec.xyz_le[1], 2))))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 2,
                QTableWidgetItem(str(new_xsec.xyz_le[2])))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 3,
                QTableWidgetItem(str(new_xsec.chord)))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 4,
                QTableWidgetItem(str(new_xsec.airfoil.name)))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 5,
                QTableWidgetItem(str(new_xsec.twist)))
        elif isinstance(self.EditedObject, asb.Fuselage):
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 0,
                QTableWidgetItem(str(round(new_xsec.xyz_c[0], 2))))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 1,
                QTableWidgetItem(str(new_xsec.xyz_c[1])))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 2,
                QTableWidgetItem(str(new_xsec.xyz_c[2])))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 3,
                QTableWidgetItem(str(new_xsec.height)))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 4,
                QTableWidgetItem(str(new_xsec.width)))
            self.XsecsTable.setItem(
                len(self.EditedObject.xsecs) - 1, 5,
                QTableWidgetItem(str(new_xsec.shape)))
    #обновлялка шпангоута
    def update_xsec(self, row, column):
        item = self.XsecsTable.item(row, column)

        if isinstance(self.EditedObject, asb.Wing):
            match column:
                case 0:
                    self.EditedObject.xsecs[row].xyz_le[0] = float(item.text())
                case 1:
                    self.EditedObject.xsecs[row].xyz_le[1] = float(item.text())
                case 2:
                    self.EditedObject.xsecs[row].xyz_le[2] = float(item.text())
                case 3:
                    self.EditedObject.xsecs[row].chord = float(item.text())
                case 4:
                    self.EditedObject.xsecs[row].airfoil = asb.Airfoil(
                        item.text())
                case 5:
                    self.EditedObject.xsecs[row].twist = float(item.text())
        elif isinstance(self.EditedObject, asb.Fuselage):
            match column:
                case 0:
                    self.EditedObject.xsecs[row].xyz_c[0] = float(item.text())
                case 1:
                    self.EditedObject.xsecs[row].xyz_c[1] = float(item.text())
                case 2:
                    self.EditedObject.xsecs[row].xyz_c[2] = float(item.text())
                case 3:
                    self.EditedObject.xsecs[row].height = float(item.text())
                case 4:
                    self.EditedObject.xsecs[row].width = float(item.text())
                case 5:
                    self.EditedObject.xsecs[row].shape = float(item.text())

        self.local_render()
    #местный рендер детали
    def local_render(self):
        self.local_airplane = asb.Airplane(
            name="local_plane",
            xyz_ref=[0.0, 0.0, 0.0],
            wings=[self.EditedObject] if isinstance(
                self.EditedObject, asb.Wing) else [],
            propulsors=[self.EditedObject] if isinstance(
                self.EditedObject, asb.Propulsor) else [],
            fuselages=[self.EditedObject] if isinstance(
                self.EditedObject, asb.Fuselage) else [],
            s_ref=1.0,  # blank value
        )
        local_plane_render = self.local_airplane.draw(
            backend='pyvista', show=False)
        self.LocRen.clear_actors()
        self.LocRen.add_mesh(
            local_plane_render,
            color='red',
            smooth_shading=False,
            show_edges=False,
            style='wireframe'
        )
        self.LocRen.background_color = '#1e1e1e'
        for i in self.local_airplane.propulsors:
            self.LocRen.add_mesh(
                pv.Cylinder(
                    center=i.xyz_c,
                    radius=i.radius,
                    height=i.length))
        self.LocRen.camera.SetPosition = self.local_airplane.aerodynamic_center
        self.LocRen.show()

#основа основ
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        Gfont = QFont("Arial", 14)
        self.resize(800, 600)
        self.setWindowTitle('SimSim FAero v 0.8')
        container = QWidget()
        container.setProperty('group', 'back')
        self.setCentralWidget(container)
        self.main_lay = QVBoxLayout()
        container.setLayout(self.main_lay)
#сохранялка и загружалка
        self.toolbar = QToolBar()
        self.addToolBar(self.toolbar)
        icon = self.style().standardIcon(
            QStyle.StandardPixmap.SP_DialogSaveButton
        )
        save_action = QAction(icon, "Сохранить", self)
        save_action.setStatusTip("Сохранить текущий документ")
        save_action.triggered.connect(self.on_save_clicked)
#
        self.toolbar.addAction(save_action)
#export thingy
        self.exportBut = QPushButton("Экспорт STEP")
        self.exportBut.setFont(Gfont)
        self.toolbar.addWidget(self.exportBut)
#simulation button
        self.optiBut = QPushButton("Симуляция")
        self.optiBut.setFont(Gfont)
        self.toolbar.addWidget(self.optiBut)
#кнопка под датабазу
        self.dataBut = QPushButton("ДБ-движителей")
        self.dataBut.setFont(Gfont)
        self.toolbar.addWidget(self.dataBut)
# лейаут лев-ренд-прав
        self.sub_lay = QHBoxLayout()
        self.main_lay.addLayout(self.sub_lay)
#элементы
        self.scrolly = QScrollArea()
        self.scrolly.setFixedWidth(200)
        self.scrolly.setWidgetResizable(True)
        self.sub_lay.addWidget(self.scrolly)
        # создание окна просмотра
        self.rendFrame = QFrame()
        self.rendFrame.setStyleSheet('''
            QFrame {
                background-color: #a1d4e6;
                border: 2px solid #231f20;
                border-radius: 2px;
            }'''
                                     )
        self.frame_lay = QVBoxLayout(self.rendFrame)
        self.frame_lay.setContentsMargins(2, 2, 2, 2)
        self.sub_lay.addWidget(self.rendFrame)
        self.renderer = QtInteractor(self)
        self.frame_lay.addWidget(self.renderer)
        self.renderer.reset_camera()
        self.renderer.add_axes()
        self.renderer.enable_ssao(radius=0.5, bias=0.01)
        self.renderer.enable_terrain_style()
        self.renderer.background_color = '#A1D4E6'
        # боковая панель
        self.side_lay = QVBoxLayout()
        self.sub_lay.addLayout(self.side_lay)
        self.tree = QScrollArea()
        self.side_lay.addWidget(self.tree)
        self.dataview = QScrollArea()
        self.side_lay.addWidget(self.dataview)
        self.tree.setWidgetResizable(True)
        self.dataview.setWidgetResizable(True)

        self.tree.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.tree.setHorizontalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.treeContainer = QWidget()
        self.treeContainer.setProperty('group', 'a')
        self.tree.setWidget(self.treeContainer)
        self.tree.setFixedWidth(200)
        self.tree_lay = QVBoxLayout(self.treeContainer)
        self.tree_lay.setAlignment(Qt.AlignmentFlag.AlignTop)

        self.NameLabel = QLabel(f'{objects['name']}:')
        self.tree_lay.addWidget(self.NameLabel)
        self.obj_widgets = {}

        self.dataview.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.dataview.setHorizontalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.dataview.setFixedWidth(200)
        self.dataview.setFixedHeight(350)
        self.dataContainer = QWidget()
        self.dataContainer.setProperty('group', 'a')
        self.data_lay = QVBoxLayout(self.dataContainer)
        self.data_lay.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.dataview.setWidget(self.dataContainer)
        self.obj_label = QLabel('')
        self.data_lay.addWidget(self.obj_label)
        self.param_lay = QFormLayout()
        self.param_lay.setRowWrapPolicy(QFormLayout.RowWrapPolicy.DontWrapRows)
        self.param_lay.setFieldGrowthPolicy(
            QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        self.data_lay.addLayout(self.param_lay)

        # Заставка
        self.mesh = pv.Cube(x_length=0.1, y_length=0.1, z_length=0.1)

        self.actor = self.renderer.add_mesh(
            self.mesh, color="orange", show_edges=True)

        # Скроллер элементов создания
        self.scrolly.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.scrolly.setHorizontalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

        self.ScrollContainer = QWidget()
        self.ScrollContainer.setProperty('group', 'a')
        self.scr_lay = QVBoxLayout(self.ScrollContainer)
        self.scr_lay.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.scrolly.setWidget(self.ScrollContainer)
        self.scrLabel = QLabel('Элементы:')
        self.scr_lay.addWidget(self.scrLabel)
        # Кнопки для добавления элементов
        self.WingBut = QPushButton("Крыло")
        self.WingBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.WingBut)
        self.StabBut = QPushButton("Гориз. Стабилизатор")
        self.StabBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.StabBut)
        self.VStabBut = QPushButton("Верт. Стабилизатор")
        self.VStabBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.VStabBut)
        self.FuseBut = QPushButton("Фюзеляж")
        self.FuseBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.FuseBut)
        self.EngiBut = QPushButton("Движитель")
        self.EngiBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.EngiBut)
        self.BattBut = QPushButton("АКБ")
        self.BattBut.setStyleSheet(main_style)
        self.scr_lay.addWidget(self.BattBut)

        # Сигналы кнопок
        self.WingBut.clicked.connect(self.wing_placed)
        self.StabBut.clicked.connect(lambda: self.stab_placed(True))
        self.VStabBut.clicked.connect(lambda: self.stab_placed(False))
        self.FuseBut.clicked.connect(self.fuselage_placed)
        self.EngiBut.clicked.connect(self.engine_placed)
        self.optiBut.clicked.connect(lambda: optimization())
        self.BattBut.clicked.connect(self.battery_placed)
        self.exportBut.clicked.connect(self.export_setup)
        self.dataBut.clicked.connect(self.data_controller)

        # Окно редактирования объекта
        self.editWindow = None
        self.editBut = None
        self.deleteBut = None

        self.overlay = None
#экспорт степа
    def export_setup(self):
        airplane = asb.Airplane(
            name=objects['name'],
            xyz_ref=[0.0, 0.0, 0.0],
            wings=[objects[i] for i in objects.keys() if 'wing' in i
                   or 'stab' in i],
            fuselages=[objects[i] for i in objects.keys() if 'fuselage' in i],
            propulsors=[objects[i] for i in objects.keys() if 'engine' in i]
        )
        airplane.export_cadquery_geometry(f'{objects['name']}.step')
#сохранение и загрузка асб файлика
    def on_save_clicked(self):
        reply = QMessageBox.question(
            self,
            "Сохранение/загрузка",
            '''Вы хотите загрузить или сохранить файл?
            (все файлы находятся в корневой папке проекта)''',
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Open,
            QMessageBox.StandardButton.Open,  # Default highlighted button
        )

        if reply == QMessageBox.StandardButton.Save:
            text, ok = QInputDialog.getText(
                self,
                "Название проекта(без расширения)",
                "File name:",
                text="YandexPlane"
            )
            if not ok:
                return
            objects['name'] = text
            airplane = asb.Airplane(
                name=objects['name'],
                xyz_ref=[0.0, 0.0, 0.0],
                wings=[objects[i] for i in objects.keys() if 'wing' in i
                       or 'stab' in i],
                fuselages=[objects[i] for i in objects.keys()
                           if 'fuselage' in i],
                propulsors=[objects[i] for i in objects.keys()
                            if 'engine' in i],
                analysis_specific_options=[objects[i] for i
                                           in objects.keys() if 'battery' in i]
            )
            airplane.save(f'{objects['name']}')
            self.NameLabel.setText(objects['name'])
        #загрузка
        else:
            text, ok = QInputDialog.getText(
                self,
                "Название проекта(без расширения)",
                "File name:",
                text="YandexPlane"
            )
            if not ok:
                return
            objects.clear()
            objects['propdb'] = 'propellers'
            objects['engidb'] = 'electric_motors'
            for i in self.obj_widgets:
                self.obj_widgets[i].deleteLater()
            airplane = asb.load(f'{text}.asb')
            objects['name'] = airplane.name
            for i in airplane.wings:
                objects[i.name] = i
            for i in airplane.fuselages:
                objects[i.name] = i
            for i in airplane.propulsors:
                objects[i.name] = i
            for i in airplane.analysis_specific_options:
                objects[i.name] = i
            self.NameLabel.setText(objects['name'])
            for i in objects:
                if isinstance(objects[i], str):
                    continue
                named = objects[i].name
                if isinstance(objects[i], asb.Wing) and \
                        objects[i].analysis_specific_options[type] == 'Кр':
                    self.obj_widgets[named] = QPushButton(
                        '--->Крыло' + named[4:])
                elif isinstance(objects[i], asb.Propulsor):
                    self.obj_widgets[named] = QPushButton(
                        '--->Движитель' + named[6:])
                elif isinstance(objects[i], asb.Wing) and \
                        objects[i].analysis_specific_options[type] == 'Ст':
                    self.obj_widgets[named] = QPushButton(
                        '--->Стабилизатор' + named[4:])
                elif isinstance(objects[i], asb.Fuselage):
                    self.obj_widgets[named] = QPushButton(
                        '--->Фюзеляж' + named[8:])
                elif str(type(objects[i])) == "<class '__main__.Battery'>":
                    self.obj_widgets[named] = QPushButton(
                        '--->АКБ' + named[7:])
                self.obj_widgets[named].setStyleSheet(tree_style)
                self.obj_widgets[named].clicked.connect(
                    lambda checked=False, name=named: self.selector(name))
                self.tree_lay.addWidget(self.obj_widgets[named])
            self.render()
#начало редактора ДБ
    def data_controller(self):
        msg = QMessageBox(self)
        msg.setIcon(QMessageBox.Icon.Question)
        msg.setWindowTitle("Редактирование датабазы")
        msg.setInformativeText("Что вы хотите редактировать?")

        propBut = msg.addButton(
            "Пропеллеры",
            QMessageBox.ButtonRole.AcceptRole)
        engiBut = msg.addButton("Двигатели", QMessageBox.ButtonRole.RejectRole)

        cancel_btn = msg.addButton("", QMessageBox.ButtonRole.RejectRole)
        cancel_btn.hide()
        msg.setEscapeButton(cancel_btn)

        msg.exec()

        # Check which button object was clicked
        if msg.clickedButton() == propBut:
            editprop = True
        elif msg.clickedButton() == engiBut:
            editprop = False
        else:
            return
        if editprop:
            self.edit_object('propdb')
        else:
            self.edit_object('engidb')

    # Вызывающие функции
    def selector(self, name):
        if self.editBut is not None:
            self.data_lay.removeWidget(self.editBut)
            self.editBut.deleteLater()
        if self.deleteBut is not None:
            self.data_lay.removeWidget(self.deleteBut)
            self.deleteBut.deleteLater()
        self.obj_label.setText(name)
        clear_form_layout(self.param_lay)
        params = []
        for i in objects[name].__dict__:
            c = objects[name].__dict__[i]
            if type(c) is str:
                pass
            else:
                c = str(c)
            params.append(QLabel(i))
            params[-1].setFixedWidth(60)
            params[-1].setWordWrap(True)
            params[-1].setAlignment(Qt.AlignmentFlag.AlignLeft |
                                    Qt.AlignmentFlag.AlignTop)
            params[-1].setMinimumHeight(params[-1].heightForWidth(60))
            params.append(QLabel(c))
            params[-1].setWordWrap(True)
            params[-1].setMaximumWidth(90)
            params[-1].setMinimumHeight(params[-1].heightForWidth(90))
            self.param_lay.addRow(params[-2], params[-1])
        self.editBut = QPushButton('Редактировать')
        self.data_lay.addWidget(self.editBut)
        self.editBut.clicked.connect(lambda: self.edit_object(name))
        self.deleteBut = QPushButton('Удалить')
        self.data_lay.addWidget(self.deleteBut)
        self.deleteBut.clicked.connect(lambda: self.delete_object(name))
#не вызывающая функция, редактирующая
    def edit_object(self, name):
        if self.editWindow is None:
            self.editWindow = EditWindow()
            self.editWindow.destroyed.connect(self.editWindow_destroyed)
            self.editWindow.show()
            self.editWindow.setWindowTitle(f"Редактирование {name}")
            self.editWindow.EditedObject = objects[name]
            if 'wing' in name or 'stab' in name or 'fuselage' in name:
                self.editWindow.setup_renderer()
                self.editWindow.local_render()
            self.editWindow.display_params()
        else:
            if name == 'propdb' or name == 'engidb':
                return
            if self.editWindow.EditedObject.name != name:
                self.editWindow.close()
                self.editWindow = None
                self.edit_object(name)
            else:
                self.editWindow.activateWindow()
#тоже не вызов, удаление
    def delete_object(self, name):
        del objects[name]
        self.obj_widgets[name].deleteLater()

        clear_form_layout(self.param_lay)
        self.render()
        self.data_lay.removeWidget(self.editBut)
        self.editBut.deleteLater()
        self.editBut = None
        self.data_lay.removeWidget(self.deleteBut)
        self.deleteBut.deleteLater()
        self.deleteBut = None
        self.obj_label.setText('')
# для исправления багов при закрытии редактора
    def editWindow_destroyed(self):
        if not isinstance(self.editWindow.EditedObject, str):
            self.selector(self.editWindow.EditedObject.name)
            self.render()
        self.editWindow = None
#вызывающие функции
#крыло
    def wing_placed(self):
        global objects
        names = [i for i in list(objects.keys()) if 'wing' in i]
        names.sort()
        if len(names) == 0:
            named = 'wing0'
        else:
            named = f"wing{int(names[-1][4:]) + 1}"

        wing = asb.Wing(
            name=named,
            symmetric=True,
            xsecs=[
                asb.WingXSec(
                    xyz_le=[
                        0.0,
                        0.0,
                        0.0],
                    chord=0.2,
                    airfoil=asb.Airfoil("naca0012")),
                asb.WingXSec(
                    xyz_le=[
                        0.05,
                        1.0,
                        0.0],
                    chord=0.1,
                    airfoil=asb.Airfoil("naca0012"))],
            analysis_specific_options={
                type: 'Кр'})
        objects[named] = wing
        self.obj_widgets[named] = QPushButton('--->Крыло' + named[4:])
        self.obj_widgets[named].setStyleSheet(tree_style)
        self.obj_widgets[named].clicked.connect(lambda: self.selector(named))
        self.tree_lay.addWidget(self.obj_widgets[named])
        self.render()
#почти крыло но чуть другое
    def stab_placed(self, simm):
        global objects
        names = [i for i in list(objects.keys()) if 'stab' in i]
        names.sort()
        if len(names) == 0:
            named = 'stab0'
        else:
            named = f"stab{int(names[-1][4:]) + 1}"
        match simm:
            case True:
                sec_xsec = asb.WingXSec(
                    xyz_le=[
                        1.05,
                        0.2,
                        0.05],
                    chord=0.1,
                    airfoil=asb.Airfoil("naca0012"))
            case False:
                sec_xsec = asb.WingXSec(
                    xyz_le=[
                        1.05,
                        0.0,
                        0.2],
                    chord=0.1,
                    airfoil=asb.Airfoil("naca0012"))
        stab = asb.Wing(
            name=named,
            symmetric=simm,
            xsecs=[
                asb.WingXSec(
                    xyz_le=[
                        1.0,
                        0.0,
                        0.0],
                    chord=0.2,
                    airfoil=asb.Airfoil("naca0012")),
                sec_xsec],
            analysis_specific_options={
                type: 'Ст'})
        objects[named] = stab
        self.render()
        self.obj_widgets[named] = (QPushButton('--->Стабилизатор' + named[4:]))
        self.obj_widgets[named].setStyleSheet(tree_style)
        self.obj_widgets[named].clicked.connect(lambda: self.selector(named))
        self.tree_lay.addWidget(self.obj_widgets[named])
#фюзеляж
    def fuselage_placed(self):
        global objects
        names = [i for i in list(objects.keys()) if 'fuselage' in i]
        names.sort()
        if len(names) == 0:
            named = 'fuselage0'
        else:
            named = f"fuselage{int(names[-1][8:]) + 1}"

        fuselage = asb.Fuselage(
            name=named,
            xsecs=[
                asb.FuselageXSec(
                    xyz_c=[-0.25, 0.0, 0.0],
                    radius=0.0
                ),
                asb.FuselageXSec(
                    xyz_c=[-0.15, 0.0, 0.0],
                    radius=0.1
                ),
                asb.FuselageXSec(
                    xyz_c=[0.1, 0.0, 0.0],
                    radius=0.15
                ),
                asb.FuselageXSec(
                    xyz_c=[1.1, 0.0, 0.0],
                    radius=0.02
                )
            ]
        )

        objects[named] = fuselage
        self.render()
        self.obj_widgets[named] = (QPushButton('--->Фюзеляж' + named[8:]))
        self.obj_widgets[named].setStyleSheet(tree_style)
        self.obj_widgets[named].clicked.connect(lambda: self.selector(named))
        self.tree_lay.addWidget(self.obj_widgets[named])
#ВМГ спавнер
    def engine_placed(self):
        global objects
        names = [i for i in list(objects.keys()) if 'engine' in i]
        names.sort()
        if len(names) == 0:
            named = 'engine0'
        else:
            named = f"engine{int(names[-1][6:]) + 1}"

        engine = asb.Propulsor(
            name=named,
            xyz_c=[-0.28, 0.0, 0.0],
            radius=(default['diameter'] / 2),
            length=0.1,
            color='gray',
            analysis_specific_options=default
        )
        objects[named] = engine
        self.render()
        self.obj_widgets[named] = (QPushButton('--->Движитель' + named[6:]))
        self.obj_widgets[named].setStyleSheet(tree_style)
        self.obj_widgets[named].clicked.connect(lambda: self.selector(named))
        self.tree_lay.addWidget(self.obj_widgets[named])
#АКБ спавнер
    def battery_placed(self):
        names = [i for i in list(objects.keys()) if 'battery' in i]
        names.sort()
        if len(names) == 0:
            named = 'battery0'
        else:
            named = f"battery{int(names[-1][7:]) + 1}"

        objects[named] = Battery(name=named,
                                 cell_weight_g=44.0,
                                 cell_voltage=3.7,
                                 coordinates=[-0.05,
                                              0.0,
                                              0.0],
                                 cell_num=6)
        self.render()
        self.obj_widgets[named] = (QPushButton('--->' + named))
        self.obj_widgets[named].setStyleSheet(tree_style)
        self.obj_widgets[named].clicked.connect(lambda: self.selector(named))
        self.tree_lay.addWidget(self.obj_widgets[named])
#ГлавРендер
    def render(self):
        norm_ren = False
        self.renderer.clear_actors()
        wings = [objects[i]
                 for i in objects.keys() if 'wing' in i or 'stab' in i]
        fuselages = [objects[i] for i in objects.keys() if 'fuselage' in i]
        eng = len(wings) + len(fuselages)
        if eng == 0:
            airplane = asb.Airplane(
                s_ref=1.0,  # пустое значение
                name="main_plane",
                xyz_ref=[0.0, 0.0, 0.0],
                propulsors=[objects[i]
                            for i in objects.keys() if 'engine' in i],
                c_ref=1.0,  # пустое значение
                b_ref=1.0  # пустое значение
            )
        else:
            norm_ren = True
            airplane = asb.Airplane(
                name="main_plane",
                xyz_ref=[0.0, 0.0, 0.0],
                wings=wings,
                fuselages=fuselages,
                propulsors=[
                    objects[i]
                    for i in objects.keys()
                    if 'engine' in i
                ]
            )
            self.plane_render = airplane.draw(backend='pyvista', show=False)
            self.renderer.add_mesh(
                self.plane_render,
                color='silver',
                smooth_shading=False,
                show_edges=False
            )
        for i in airplane.propulsors:
            self.renderer.add_mesh(
                pv.Cylinder(
                    center=i.xyz_c,
                    radius=i.radius,
                    height=i.length))
        self.renderer.show()
        batts = {}
        for i in [objects[i] for i in objects.keys() if 'battery' in i]:
            batts[i.name] = i
        #оверлейные детали
        if len(batts) > 0 or norm_ren:
            # рендер оверлейных деталей
            self.overlay = None
            self.overlay = pv.Renderer(self.renderer)
            self.overlay.SetLayer(1)
            self.overlay.camera = self.renderer.camera
            self.renderer.ren_win.SetNumberOfLayers(2)
            self.renderer.ren_win.AddRenderer(self.overlay)
            self.overlay.InteractiveOff()
            #фикс масштаба
            self.camera_box = pv.Sphere(radius=4)
            camera_fixer = self.renderer.add_mesh(
                self.camera_box, opacity=0.0, pickable=False)
            self.renderer.renderer.remove_actor(camera_fixer)
            self.overlay.add_actor(camera_fixer)
            #завод АКБ
            if len(batts) > 0:
                batt_ren = {}
                for i in batts:
                    # задание геометрии батареи по кол-ву банок
                    match batts[i].cell_num:
                        case 1:
                            a, b = 1, 1
                        case 2:
                            a, b = 2, 1
                        case 3:
                            a, b = 3, 1
                        case 4:
                            a, b = 2, 2
                        case _:
                            a, b = batts[i].cell_num / 2, 2
                    batt_ren[i] = self.renderer.add_mesh(
                        pv.Cube(
                            x_length=(
                                0.018 * a),
                            z_length=(
                                0.018 * b),
                            y_length=0.07,
                            center=batts[i].coordinates),
                        color='red')
                    self.renderer.renderer.remove_actor(batt_ren[i])
                    self.overlay.add_actor(batt_ren[i])
            # рендер центра масс
            CoM = list(mass_and_CoM()[1])
            CoM_ren = self.renderer.add_mesh(
                pv.Sphere(radius=0.025, center=CoM), color='yellow')
            self.renderer.renderer.remove_actor(CoM_ren)
            self.overlay.add_actor(CoM_ren)
            # рендер аэродинамически нейтральной точки
            N_P = NeuPoint(airplane)
            if N_P is not None:
                N_P_ren = self.renderer.add_mesh(
                    pv.Sphere(
                        radius=0.025,
                        center=list(N_P)),
                    color='cyan')
                self.renderer.renderer.remove_actor(N_P_ren)
                self.overlay.add_actor(N_P_ren)
        elif self.overlay is not None:
            self.overlay = None
        self.renderer.reset_camera(
            bounds=self.renderer.renderer.ComputeVisiblePropBounds())

    def closeEvent(self, event):
        self.renderer.close()
        event.accept()

#поп ап начала симуляции
class inputPopup(QDialog):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Ввод данных")
        self.setMinimumWidth(300)

        self.lay = QVBoxLayout(self)

        self.info_label = QLabel(
            "Вся необходимая геометрия задана. Задайте параметры и тип анализа"
        )
        self.info_label.setWordWrap(True)
        self.lay.addWidget(self.info_label)

        form_layout = QFormLayout()
        self.velocity = QRadioButton('Скорость')
        self.velocity.setChecked(True)
        self.stability = QRadioButton('Стабильность')
        form_layout.addRow(self.velocity, self.stability)
        self.type_opt = QButtonGroup()
        self.type_opt.addButton(self.velocity, 1)
        self.type_opt.addButton(self.stability, 2)
        self.input_alt = QLineEdit(self)
        self.input_g = QLineEdit(self)
        self.input_v = QLineEdit(self)

        self.input_alt.setPlaceholderText("100")
        self.input_g.setPlaceholderText("4")
        self.input_v.setPlaceholderText("25")

        form_layout.addRow("Высота полета(м):", self.input_alt)
        form_layout.addRow("Макс. перегрузка(g):", self.input_g)
        form_layout.addRow("Предполагаемая скорость(м/с):", self.input_v)
        self.lay.addLayout(form_layout)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel,
            self,
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        self.lay.addWidget(buttons)

    def get_inputs(self):
        # интерпретирование полученных значений
        c = self.type_opt.checkedId()
        try:
            a = int(self.input_alt.text())
        except BaseException:
            a = 100
        try:
            b = int(self.input_g.text())
        except BaseException:
            b = 4
        try:
            v_0 = int(self.input_v.text())
        except BaseException:
            v_0 = 25
        return a, b, v_0, c

#работа с массами
def mass_and_CoM(g_max=4):
    # вычисление массы и центра масс для рендера и симуляции
    batts = [objects[i] for i in objects if 'battery' in i]
    rho_petg = 1270.0
    t_wall = 0.0004
    k1 = 1.42
    k2 = 0.0028

    airplane = asb.Airplane(
        name="main_plane",
        xyz_ref=[0.0, 0.0, 0.0],
        wings=[objects[i] for i in objects.keys() if 'wing' in i
               or 'stab' in i],
        fuselages=[objects[i] for i in objects.keys() if 'fuselage' in i],
        propulsors=[objects[i] for i in objects.keys() if 'engine' in i]
    )
    mass = 0
    masses = []
    for i in batts:
        m_b = i.cell_num * i.cell_weight_g / 1000
        mass += m_b
        masses.append((i.coordinates, m_b))
    for i in airplane.fuselages:
        m_b = (i.area_wetted() * t_wall + i.volume() * 0.006) * rho_petg
        mass += m_b
        vols = i.volume(_sectional=True)  # список объёмов N-1 секций
        xsec_centers = np.array([xsec.xyz_c for xsec in i.xsecs])
        section_centers = 0.5 * (xsec_centers[:-1] + xsec_centers[1:])
        total_vol = np.sum(vols)
        xyz_cg = np.sum(section_centers * np.array(vols)
                        [:, None], axis=0) / total_vol
        masses.append((xyz_cg, m_b))
    for i in airplane.propulsors:
        mass_i = i.analysis_specific_options['mass_g'] / 1000
        mass += mass_i
        masses.append((i.xyz_c, mass_i))
    wing_am = len(airplane.wings)
    last_w = 0
    for i in airplane.wings:
        last_w += 1
        b = max([j.xyz_le[1] for j in i.xsecs])
        load_factor = (
            g_max * mass * 5
            + (wing_am - last_w + 1)
            * 0.088
            * (2 * b / i.mean_aerodynamic_chord())
        )
        m_b = k1 * i.area() + k2 * (2 * b) ** 3 * load_factor**0.5
        mass += m_b
        masses.append(([i.aerodynamic_center()[0], i.aerodynamic_center()[
                      1], i.aerodynamic_center()[2]], m_b))

    c_m = [0, 0, 0]
    for i in masses:
        c_m[0] += i[0][0] * i[1] / mass
        c_m[1] += i[0][1] * i[1] / mass
        c_m[2] += i[0][2] * i[1] / mass
    return mass, c_m

#+- быстрый расчет НТ
def NeuPoint(airplane):
    if len(airplane.wings) == 0:
        return None
    # Вычисление аэродинамически нейтральной точки
    for i in airplane.fuselages:
        y_tot = 0
        x_tot = 0
        for j in i.xsecs:
            y_tot += j.width
            x_tot += j.xyz_c[0]
        y_m = y_tot / (len(i.xsecs) * 2)
        x_m = x_tot / len(i.xsecs)
        x_0 = i.xsecs[0].xyz_c[0]
        x_1 = i.xsecs[-1].xyz_c[0]
        x_len = np.abs(x_1 - x_0)
        airplane.wings.append(
            asb.Wing(
                name='fusWing',
                symmetric=True,
                xsecs=[
                    asb.WingXSec(
                        xyz_le=[
                            x_m,
                            0.0,
                            0.0],
                        chord=x_len,
                        airfoil=asb.Airfoil("naca0012")),
                    asb.WingXSec(
                        xyz_le=[
                            x_m,
                            y_m,
                            0.0],
                        chord=x_len,
                        airfoil=asb.Airfoil("naca0012"))],
                analysis_specific_options={
                    type: 'Кр'}))
        del airplane.wings[-1]
    op1 = asb.OperatingPoint(velocity=20, alpha=1.99)
    op2 = asb.OperatingPoint(velocity=20, alpha=2.01)
    aero1 = asb.VortexLatticeMethod(
        airplane=airplane,
        op_point=op1,
        spanwise_resolution=8,
        chordwise_resolution=4).run()
    aero2 = asb.VortexLatticeMethod(
        airplane=airplane,
        op_point=op2,
        spanwise_resolution=8,
        chordwise_resolution=4).run()
    if "x_np" in aero1:
        x_np = float(np.squeeze(aero1["x_np"]))
    else:
        dCm = float(np.squeeze(aero2["Cm"] - aero1["Cm"]))
        dCL = float(np.squeeze(aero2["CL"] - aero1["CL"]))
        mac = float(airplane.c_ref)
        x_np = float(airplane.xyz_ref[0]) - mac * (dCm / dCL)
    return [
        x_np,
        float(airplane.xyz_ref[1]),
        float(airplane.xyz_ref[2]),
    ]


# оптимизатор
def optimization():
    altitude_0 = 100
    g_max = 4
    try:
        check = asb.Airplane(
            name="main_plane",
            xyz_ref=[0.0, 0.0, 0.0],
            wings=[objects[i] for i in objects.keys() if 'wing' in i
                   or 'stab' in i],
            fuselages=[objects[i] for i in objects.keys() if 'fuselage' in i],
            propulsors=[objects[i] for i in objects.keys() if 'engine' in i]
        )
    except BaseException:
        QMessageBox.critical(
            ex,
            "Ошибка",
            '''Геометрия самолета не достаточно задана.
            Проверьте наличие крыльев'''
        )
        return
    dialog = inputPopup()
    if dialog.exec() == QDialog.DialogCode.Accepted:
        altitude_0, g_max, v_0, opt_type = dialog.get_inputs()
    else:
        return
    V_batt = 0
    batts = [objects[i] for i in objects if 'battery' in i]
    for i in batts:
        V_batt += i.cell_voltage * i.cell_num

    airplane = asb.Airplane(
        name="main_plane",
        xyz_ref=[0.0, 0.0, 0.0],
        wings=[objects[i] for i in objects.keys() if 'wing' in i
               or 'stab' in i],
        fuselages=[objects[i] for i in objects.keys() if 'fuselage' in i],
        propulsors=[objects[i] for i in objects.keys() if 'engine' in i]
    )
    main_wings = [objects[i] for i in objects.keys() if 'wing' in i]
    s = 0
    c = 0
    b = []
    for i in main_wings:
        s += i.area()
        c += i.mean_aerodynamic_chord() * i.area()
        b.append(i.span())
    airplane.s_ref = s
    airplane.c_ref = c / s
    airplane.b_ref = max(b)
    mass, CoM = mass_and_CoM(g_max)
    atmosphere = asb.Atmosphere(altitude=altitude_0)
    rho = atmosphere.density()
    match opt_type:
        #скоростной
        case 1:
            opti = asb.Opti()
            V = opti.variable(
                init_guess=v_0,
                lower_bound=2.0,
                upper_bound=200.0)
            alpha = opti.variable(
                init_guess=0.8,
                lower_bound=-10.0,
                upper_bound=30.0)
            n_dict = {}
            for i in airplane.propulsors:
                n_dict[i.name] = opti.variable(
                    init_guess=520.0, lower_bound=20.0, upper_bound=4000.0)

            thrust = 0
#Физика...
            for i in airplane.propulsors:
                opt = i.analysis_specific_options
                kv = opt['kv'] * 2 * np.pi / 60
                kt = 1 / kv

                n = n_dict[i.name]

                J = V / (n * opt['diameter'])

                Ct = opt['a'] - opt['b'] * J
                Cq = opt['c'] + opt['d'] * J + opt['e'] * (J ** 2)

                thrust0 = Ct * rho * (n ** 2) * (opt['diameter'] ** 4)
                Torq_prop = Cq * rho * (n ** 2) * (opt['diameter'] ** 5)

                omega = 2 * np.pi * n
                V_back = omega * kt
                i_0 = (V_batt - V_back) / opt['R0']
                Torq_mot = kt * (i_0 - opt['I0'])

                opti.subject_to(Torq_mot == Torq_prop)
                thrust += thrust0

            analysis = asb.AeroBuildup(
                airplane=airplane,
                op_point=asb.OperatingPoint(
                    atmosphere=atmosphere,
                    velocity=V,
                    alpha=alpha,
                    beta=0.0
                )
            )
            results = analysis.run()
            Lift = results['L']
            Drag = results['D']
            weight = mass * 9.81

            opti.subject_to(thrust * np.cosd(alpha) == Drag)
            opti.subject_to(weight == Lift + thrust * np.sind(alpha))
#конец физики
            opti.minimize(0)
            try:
                sol = opti.solve()
                print(f"Скорость полета V: {sol.value(V):.2f} м/с")
                print(f"Тяга / Сопротивление: {sol.value(thrust):.2f} Н")
                print(sol.value(alpha))
                print('mass:', mass)
                msg = QMessageBox(ex)
                msg.setIcon(QMessageBox.Icon.Information)
                msg.setWindowTitle("Результаты")
                msg.setText(f'''Ориентировачная масса: {round(mass, 3)} кг
                Скорость полета V: {sol.value(V):.2f} м/с
                Тяга / Сопротивление: {sol.value(thrust):.2f} Н
                Угол атаки: {round(sol.value(alpha), 4)}°''')
                msg.setStandardButtons(QMessageBox.StandardButton.Ok)
                msg.exec()
            except RuntimeError as e:
                QMessageBox.critical(
                    ex,
                    "Ошибка",
                    f'''\t[ОШИБКА РЕШАТЕЛЯ]: Система несовместна.
            Возможно тяга слишком мала для взлета или вес велик
            Значения на последней итерации:
            V = {opti.debug.value(V):.2f} м/с
            Total Thrust = {opti.debug.value(thrust):.2f} Н
            Drag Aircraft = {opti.debug.value(Drag):.2f} Н
            Lift = {opti.debug.value(Lift)}
            weight = {mass * 9.81}
            alpha = {opti.debug.value(alpha)}'''
                )
                print(
                    "\n[ОШИБКА РЕШАТЕЛЯ]:Значения на последней итерации:")
                print(f"V = {opti.debug.value(V):.2f} м/с")
                print(f"Total Thrust = {opti.debug.value(thrust):.2f} Н")
                print(f"Drag Aircraft = {opti.debug.value(Drag):.2f} Н")
                for p in airplane.propulsors:
                    print(
                        f"{p.name} n = \
                            {opti.debug.value(n_dict[p.name]):.1f} Гц")
                print(opti.debug.value(Lift))
                print(opti.debug.value(alpha))
                print('mass:', mass)
                print("Ошибка оптимизации:", e)
                opti.debug.show_infeasibilities(1e-4)
        case 2:
            #стабильность
            print('starting stability analysis')
            airplane.xyz_ref = CoM

            analysis = asb.VortexLatticeMethod(
                airplane=airplane,
                op_point=asb.OperatingPoint(
                    atmosphere=atmosphere,
                    velocity=v_0,
                    alpha=1.5,
                    beta=0.0
                ),
                spanwise_resolution=12,
                chordwise_resolution=6,
                vortex_core_radius=1e-8,
            )
            aero = analysis.run_with_stability_derivatives(
                alpha=True,
                beta=True,
                p=True,      # крен
                q=True,      # тангаж
                r=True       # рысканье
            )
            mac = airplane.wings[0].mean_aerodynamic_chord()
            x_cg = airplane.xyz_ref[0]
            static_margin = (aero["x_np"] - x_cg) / mac
            print(static_margin)
            print(aero["Cma"])
            print(aero["Cmq"])
            print(aero["Cnb"])
            print(aero["Cnr"])
            print(aero["Clb"])
            print(aero["Clp"])
            #таблица(матрица????) значений для условий
            condo = [
                [static_margin, -1, 0.0, 0.06, 0.16, 'static_margin'],
                [aero["Cma"], 1, 0.0, -0.35, -1.20, 'Cma'],
                [aero["Cmq"], 1, 0.0, -5.0, -30.0, 'Cmq'],
                [aero["Cnb"], -1, 0.0, 0.05, 0.22, 'Cnb'],
                [aero["Cnr"], 1, 0.0, -0.05, -0.25, 'Cnr'],
                [aero["Clb"], 1, 0.0, -0.03, -0.15, 'Clb'],
                [aero["Clp"], 1, 0.0, -0.25, -0.60, 'Clp'],
            ]
            results = []
            #определение качества
            for i in range(7):
                oper = condo[i]
                x = oper[0]
                if oper[1] > 0:
                    if x > oper[2]:
                        result = 0
                    elif oper[2] > x > oper[3]:
                        result = 1
                    elif oper[3] > x > oper[4]:
                        result = 2
                    elif oper[4] > x:
                        result = 3
                    else:
                        result = -1
                elif oper[1] < 0:
                    if x < oper[2]:
                        result = 0
                    elif oper[2] < x < oper[3]:
                        result = 1
                    elif oper[3] < x < oper[4]:
                        result = 2
                    elif oper[4] < x:
                        result = 3
                    else:
                        result = -1
                else:
                    result = -2
                match result:
                    case 0:
                        results.append('ужасно')
                    case 1:
                        results.append('мало')
                    case 2:
                        results.append('идеально')
                    case 3:
                        results.append('много')
                    case -1:
                        results.append('ERR 1')
                    case -2:
                        results.append('ERR +-')
            msg = QMessageBox(ex)
            msg.setIcon(QMessageBox.Icon.Information)
            msg.setWindowTitle("Результаты")
            msg.setText(f'''    запас устойчивости: {results[0]}
            Устойчивости (статическая/демпфирующая)
            тангаж\tстат: {results[1]} / демп: {results[2]}
            крен\tстат: {results[3]} / демп: {results[4]}
            рысканье\tстат: {results[5]} / демп: {results[6]}''')
            msg.setStandardButtons(QMessageBox.StandardButton.Ok)
            msg.exec()
            filename = f"{objects.get('name') or airplane.name}.txt"
            with open(filename, "w", encoding="utf-8") as file:
                for i in condo:
                    file.write(i[-1] + ' = ' + str(i[0]) + '\n')

#общая инициализация
if __name__ == '__main__':
    app = QApplication(sys.argv)
    ex = MainWindow()
    ex.setStyleSheet(main_style)
    ex.show()
    sys.exit(app.exec())
