classdef List < handle
    %LIST Односвязный список произвольных значений MATLAB.
    %
    %   lst = List()              пустой список
    %   lst = List(a, b, c)       список из переданных элементов
    %
    %   Методы:
    %     append, prepend, insert, get, set, remove, find
    %     clear, toCell, disp
    %
    %   Зависимые свойства:
    %     Count    число элементов
    %     IsEmpty  true, если список пуст

    properties (Access = private)
        Head = []
        Tail = []
        N = 0
    end

    properties (Dependent)
        Count
        IsEmpty
    end

    methods
        function obj = List(varargin)
            for k = 1:nargin
                obj.append(varargin{k});
            end
        end

        function n = get.Count(obj)
            n = obj.N;
        end

        function tf = get.IsEmpty(obj)
            tf = obj.N == 0;
        end

        function append(obj, value)
            %APPEND Добавляет значение в конец списка.
            node = ListNode(value);
            if obj.IsEmpty
                obj.Head = node;
            else
                obj.Tail.Next = node;
            end
            obj.Tail = node;
            obj.N = obj.N + 1;
        end

        function prepend(obj, value)
            %PREPEND Добавляет значение в начало списка.
            node = ListNode(value, obj.Head);
            obj.Head = node;
            if obj.N == 0
                obj.Tail = node;
            end
            obj.N = obj.N + 1;
        end

        function insert(obj, index, value)
            %INSERT Вставляет значение по индексу (1..Count+1).
            obj.mustBeValidInsertIndex(index);
            if index == 1
                obj.prepend(value);
                return
            end
            if index == obj.N + 1
                obj.append(value);
                return
            end
            prev = obj.nodeAt(index - 1);
            prev.Next = ListNode(value, prev.Next);
            obj.N = obj.N + 1;
        end

        function value = get(obj, index)
            %GET Возвращает значение по индексу (нумерация с 1).
            node = obj.nodeAt(index);
            value = node.Value;
        end

        function set(obj, index, value)
            %SET Заменяет значение по индексу.
            node = obj.nodeAt(index);
            node.Value = value;
        end

        function value = remove(obj, index)
            %REMOVE Удаляет узел по индексу и возвращает его значение.
            obj.mustBeValidIndex(index);
            if index == 1
                value = obj.Head.Value;
                obj.Head = obj.Head.Next;
                if obj.N == 1
                    obj.Tail = [];
                end
                obj.N = obj.N - 1;
                return
            end
            prev = obj.nodeAt(index - 1);
            target = prev.Next;
            value = target.Value;
            prev.Next = target.Next;
            if index == obj.N
                obj.Tail = prev;
            end
            obj.N = obj.N - 1;
        end

        function index = find(obj, value)
            %FIND Первый индекс значения или [] если не найдено.
            index = [];
            node = obj.Head;
            k = 1;
            while ~isempty(node)
                if isequal(node.Value, value)
                    index = k;
                    return
                end
                node = node.Next;
                k = k + 1;
            end
        end

        function clear(obj)
            %CLEAR Удаляет все элементы.
            obj.Head = [];
            obj.Tail = [];
            obj.N = 0;
        end

        function c = toCell(obj)
            %TOCELL Содержимое списка в виде массива ячеек 1-by-N.
            c = cell(1, obj.N);
            node = obj.Head;
            k = 1;
            while ~isempty(node)
                c{k} = node.Value;
                node = node.Next;
                k = k + 1;
            end
        end

        function disp(obj)
            if obj.IsEmpty
                fprintf('List (empty)\n');
                return
            end
            fprintf('List (%d):\n', obj.N);
            node = obj.Head;
            k = 1;
            while ~isempty(node)
                fprintf('  [%d] %s\n', k, obj.valueToString(node.Value));
                node = node.Next;
                k = k + 1;
            end
        end
    end

    methods (Access = private)
        function node = nodeAt(obj, index)
            obj.mustBeValidIndex(index);
            node = obj.Head;
            for k = 2:index
                node = node.Next;
            end
        end

        function mustBeValidIndex(obj, index)
            if ~(isscalar(index) && isnumeric(index) && index == floor(index) ...
                    && index >= 1 && index <= obj.N)
                error('List:IndexOutOfRange', ...
                    'Index must be an integer in 1..%d.', obj.N);
            end
        end

        function mustBeValidInsertIndex(obj, index)
            if ~(isscalar(index) && isnumeric(index) && index == floor(index) ...
                    && index >= 1 && index <= obj.N + 1)
                error('List:IndexOutOfRange', ...
                    'Insert index must be an integer in 1..%d.', obj.N + 1);
            end
        end
    end

    methods (Static, Access = private)
        function s = valueToString(value)
            if ischar(value)
                s = value;
            elseif isnumeric(value) && isscalar(value)
                s = num2str(value);
            else
                s = class(value);
            end
        end
    end
end
